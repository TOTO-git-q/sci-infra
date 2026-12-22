"""Offline local loader and inference pipeline for Google DeepMind CellGemma (google/cellgemma-e4b)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import safetensors.torch
import torch
from torch import nn
from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig

DEFAULT_MODEL_DIR = str(Path(__file__).resolve().parents[2] / "models/cellgemma-e4b")

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

AVAILABLE_DECODERS = (
    "dong",
    "emeraldbay",
    "hepg2",
    "jurkat",
    "k562",
    "l1000",
    "norman",
    "parse",
    "rpe1",
    "sciplex",
    "tahoe",
    "tisch",
    "vcc",
)


def load_local_json(model_dir: str | Path, rel_path: str) -> Any:
    """Load a JSON file from the local CellGemma model directory."""
    target = Path(model_dir) / rel_path
    if not target.is_file():
        raise FileNotFoundError(f"Missing local model asset: {target}")
    with target.open("r", encoding="utf-8") as f:
        return json.load(f)


class ExpressionDecoder(nn.Module):
    """MLP decoder that predicts the expression change relative to baseline.

    The raw output goes through an ELU-like activation scaled by the control
    expression. This keeps negative deltas above baseline, so the predicted
    expression (baseline + delta) is never negative.
    """

    def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder(
    dataset: str,
    model_dir: str | Path = DEFAULT_MODEL_DIR,
) -> tuple[ExpressionDecoder, dict[str, float]]:
    """Load the named ExpressionDecoder and its global mean deltas from local disk."""
    model_path = Path(model_dir)
    cfg = load_local_json(model_path, f"decoders/{dataset}/config.json")
    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    weights_path = model_path / "decoders" / dataset / "model.safetensors"
    if not weights_path.is_file():
        raise FileNotFoundError(f"Missing decoder weights: {weights_path}")
    decoder.load_state_dict(safetensors.torch.load_file(str(weights_path)))
    mean_deltas = load_local_json(model_path, f"decoders/{dataset}/mean_delta_global.json")
    return decoder.eval(), mean_deltas


def load_control_cell(
    dataset: str,
    cell_idx: int,
    mean_deltas: dict[str, float],
    controls_all: dict[str, Any] | None = None,
    model_dir: str | Path = DEFAULT_MODEL_DIR,
) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Return (genes, control_expression, mean_shift_baseline) for a sample cell."""
    if controls_all is None:
        controls_all = load_local_json(model_dir, "controls_sample.json")
    if dataset not in controls_all:
        raise KeyError(f"Dataset '{dataset}' not found in controls_sample.json")
    controls = controls_all[dataset]
    genes = [g.upper() for g in controls["genes"]]
    cell = controls["cells"][cell_idx]
    ctrl_expr = np.array(cell["expression"], dtype=np.float32)
    mean_deltas_upper = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([mean_deltas_upper[g] for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)
    return genes, ctrl_expr, baseline


def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
    """Format the top-k expressed genes, highest first, as a space-separated sentence."""
    ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(
    perturbation_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
) -> str:
    """Build the fixed CellGemma prompt expected by Stage 1."""
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def _compute_gpu_budget_gib(gpu_headroom_gb: float) -> float:
    if not torch.cuda.is_available():
        return 0.0
    free_bytes, _ = torch.cuda.mem_get_info(0)
    free_gib = free_bytes / (1024**3)
    return max(1.0, round(free_gib - gpu_headroom_gb, 2))


def load_model_and_tokenizer(
    model_dir: str | Path = DEFAULT_MODEL_DIR,
    mode: str = "auto",
    gpu_headroom_gb: float = 1.2,
    cpu_max_gb: int = 24,
) -> tuple[Any, Any, str]:
    """Load CellGemma tokenizer and model strictly from local files.

    Modes:
      - "4bit": NF4 4-bit quantization via bitsandbytes with CPU offload enabled.
      - "bf16": Native bfloat16 with GPU+CPU hybrid device_map="auto".
      - "cpu":  Full bfloat16 on CPU only.
      - "auto": Selects "4bit" when CUDA has >= 2.5 GiB free VRAM, else "bf16"/"cpu".
    """
    model_path = str(Path(model_dir))
    selected_mode = mode.lower()
    if selected_mode == "auto":
        if torch.cuda.is_available():
            free_gib = torch.cuda.mem_get_info(0)[0] / (1024**3)
            selected_mode = "4bit" if free_gib >= 2.5 else "bf16"
        else:
            selected_mode = "cpu"

    tokenizer = AutoTokenizer.from_pretrained(model_path, local_files_only=True)

    if selected_mode == "4bit":
        if not torch.cuda.is_available():
            raise RuntimeError("4-bit mode requires CUDA.")
        gpu_budget = _compute_gpu_budget_gib(gpu_headroom_gb)
        qcfg = BitsAndBytesConfig(
            load_in_4bit=True,
            bnb_4bit_compute_dtype=torch.bfloat16,
            bnb_4bit_quant_type="nf4",
            bnb_4bit_use_double_quant=True,
            llm_int8_enable_fp32_cpu_offload=True,
        )
        model = AutoModelForCausalLM.from_pretrained(
            model_path,
            local_files_only=True,
            quantization_config=qcfg,
            device_map="auto",
            max_memory={0: f"{gpu_budget}GiB", "cpu": f"{cpu_max_gb}GiB"},
            dtype=torch.bfloat16,
        ).eval()
    elif selected_mode == "bf16":
        if torch.cuda.is_available():
            gpu_budget = _compute_gpu_budget_gib(gpu_headroom_gb)
            model = AutoModelForCausalLM.from_pretrained(
                model_path,
                local_files_only=True,
                device_map="auto",
                max_memory={0: f"{gpu_budget}GiB", "cpu": f"{cpu_max_gb}GiB"},
                dtype=torch.bfloat16,
            ).eval()
        else:
            model = AutoModelForCausalLM.from_pretrained(
                model_path,
                local_files_only=True,
                device_map="cpu",
                dtype=torch.bfloat16,
            ).eval()
    elif selected_mode == "cpu":
        model = AutoModelForCausalLM.from_pretrained(
            model_path,
            local_files_only=True,
            device_map="cpu",
            dtype=torch.bfloat16,
        ).eval()
    else:
        raise ValueError(f"Unsupported mode '{mode}'. Choose from: auto, 4bit, bf16, cpu.")

    return model, tokenizer, selected_mode


def generate(
    model: Any,
    tokenizer: Any,
    prompt: str,
    temperature: float = 0.7,
    max_new_tokens: int = 8192,
) -> str:
    """Generate ranked residual DEGs (+GENE / -GENE) with CellGemma Stage 1."""
    input_device = model.get_input_embeddings().weight.device
    inputs = tokenizer(
        f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n",
        return_tensors="pt",
        add_special_tokens=False,
    ).to(input_device)
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [eid for eid in (tokenizer.eos_token_id, eot_id) if eid is not None]
    with torch.no_grad():
        outputs = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            do_sample=True,
            temperature=temperature,
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=eos_ids,
        )
    return tokenizer.decode(
        outputs[0, inputs["input_ids"].shape[1] :],
        skip_special_tokens=True,
    ).strip()


def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str]]:
    """Split Stage 1 output into known upregulated and downregulated genes."""
    tokens = text.split()
    up = [t[1:].upper() for t in tokens if t.startswith("+")]
    down = [t[1:].upper() for t in tokens if t.startswith("-")]
    up = [g for g in up if g in gene_to_idx]
    down = [g for g in down if g in gene_to_idx]
    return up, down


def reconstruct(
    text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: ExpressionDecoder,
) -> tuple[np.ndarray, np.ndarray]:
    """Reconstruct (predicted_expr, predicted_lfc) using Stage 2 ExpressionDecoder."""
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(text, gene_to_idx)
    residual_vec = np.zeros_like(baseline)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        feats, ctrl_vals, idxs = [], [], []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = gene_to_idx[g]
                feats.append(
                    [is_up, float(rank), float(len(up)), float(len(down))] + task_oh
                )
                ctrl_vals.append(float(baseline[idx]))
                idxs.append(idx)
        with torch.no_grad():
            deltas = decoder(
                torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrl_vals, dtype=torch.float32),
            )
        residual_vec[idxs] = deltas.cpu().numpy().flatten()
    predicted_expr = baseline + residual_vec
    return predicted_expr, predicted_expr - ctrl_expr


def predict(
    model: Any,
    tokenizer: Any,
    dataset: str,
    perturbation_text: str,
    cell_idx: int = 0,
    temperature: float = 0.7,
    max_new_tokens: int = 8192,
    model_dir: str | Path = DEFAULT_MODEL_DIR,
    controls_all: dict[str, Any] | None = None,
) -> tuple[str, np.ndarray, np.ndarray, list[str]]:
    """Run full Stage 1 + Stage 2 prediction for one control cell."""
    decoder, mean_deltas = load_decoder(dataset, model_dir=model_dir)
    genes, ctrl_expr, baseline = load_control_cell(
        dataset,
        cell_idx,
        mean_deltas,
        controls_all=controls_all,
        model_dir=model_dir,
    )
    prompt = build_prompt(perturbation_text, genes, ctrl_expr, baseline)
    text = generate(
        model,
        tokenizer,
        prompt,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
    )
    predicted_expr, predicted_lfc = reconstruct(
        text, genes, ctrl_expr, baseline, decoder
    )
    return text, predicted_expr, predicted_lfc, genes


def _build_perturbation_text_from_args(args: argparse.Namespace, model_dir: str) -> str:
    if args.perturbation_text:
        return args.perturbation_text
    if args.gene:
        kg = load_local_json(model_dir, "kg_sentences.json")
        gene_key = args.gene.upper()
        if gene_key not in kg:
            raise KeyError(f"Gene '{gene_key}' not found in kg_sentences.json")
        return f"Gene knockdown: {kg[gene_key].strip()}"
    if args.drug:
        lines = [f"Drug name: {args.drug}"]
        if args.smiles:
            lines.append(f"Drug SMILES: {args.smiles}")
        if args.conc:
            lines.append(f"Concentration: {args.conc}")
        return "\n".join(lines)
    raise ValueError("Provide --drug, --gene, or --perturbation-text.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run local CellGemma perturbation prediction.")
    parser.add_argument("--model-dir", default=DEFAULT_MODEL_DIR)
    parser.add_argument("--dataset", default="tahoe", choices=AVAILABLE_DECODERS)
    parser.add_argument("--cell-idx", type=int, default=0)
    parser.add_argument("--drug", default=None, help="Small molecule name")
    parser.add_argument("--smiles", default=None, help="Small molecule SMILES")
    parser.add_argument("--conc", default=None, help="Concentration, e.g. '0.5 uM'")
    parser.add_argument("--gene", default=None, help="HGNC gene symbol for knockdown")
    parser.add_argument("--perturbation-text", default=None, help="Raw perturbation text block")
    parser.add_argument("--mode", default="auto", choices=("auto", "4bit", "bf16", "cpu"))
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--max-new-tokens", type=int, default=512)
    parser.add_argument("--out-json", default=None, help="Optional path to save JSON results")
    args = parser.parse_args()

    pert_text = _build_perturbation_text_from_args(args, args.model_dir)
    model, tokenizer, active_mode = load_model_and_tokenizer(
        model_dir=args.model_dir,
        mode=args.mode,
    )
    text, pred_expr, pred_lfc, genes = predict(
        model=model,
        tokenizer=tokenizer,
        dataset=args.dataset,
        perturbation_text=pert_text,
        cell_idx=args.cell_idx,
        temperature=args.temperature,
        max_new_tokens=args.max_new_tokens,
        model_dir=args.model_dir,
    )
    up, down = parse_genes(text, {g: i for i, g in enumerate(genes)})
    print(f"[mode={active_mode}] dataset={args.dataset} cell_idx={args.cell_idx}")
    print(f"up_genes={len(up)} down_genes={len(down)} expr_shape={pred_expr.shape}")
    print(f"text_preview: {text[:300]}")
    if args.out_json:
        out = {
            "dataset": args.dataset,
            "cell_idx": args.cell_idx,
            "mode": active_mode,
            "perturbation_text": pert_text,
            "raw_text": text,
            "up_genes": up,
            "down_genes": down,
            "genes": genes,
            "predicted_expr": pred_expr.tolist(),
            "predicted_lfc": pred_lfc.tolist(),
        }
        Path(args.out_json).write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"Saved result JSON to {args.out_json}")


if __name__ == "__main__":
    main()
