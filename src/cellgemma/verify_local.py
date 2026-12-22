"""End-to-end offline verification for the local CellGemma deployment."""

from __future__ import annotations

import gc
import time
from pathlib import Path

import numpy as np
import torch

from cellgemma_local import (
    AVAILABLE_DECODERS,
    DEFAULT_MODEL_DIR,
    load_decoder,
    load_local_json,
    load_model_and_tokenizer,
    parse_genes,
    predict,
)

REQUIRED_ROOT_FILES = (
    "config.json",
    "generation_config.json",
    "tokenizer.json",
    "tokenizer_config.json",
    "controls_sample.json",
    "kg_sentences.json",
    "model.safetensors.index.json",
    "model-00001-of-00003.safetensors",
    "model-00002-of-00003.safetensors",
    "model-00003-of-00003.safetensors",
)


def check_model_files(model_dir: Path) -> None:
    print(f"[1/4] Checking local model files in {model_dir}...")
    for rel in REQUIRED_ROOT_FILES:
        p = model_dir / rel
        if not p.is_file() or p.stat().st_size == 0:
            raise RuntimeError(f"Missing or empty model file: {p}")
    for dec in AVAILABLE_DECODERS:
        for fn in ("config.json", "mean_delta_global.json", "model.safetensors"):
            p = model_dir / "decoders" / dec / fn
            if not p.is_file() or p.stat().st_size == 0:
                raise RuntimeError(f"Missing or empty decoder file: {p}")
    print(f"  OK: All root assets and all {len(AVAILABLE_DECODERS)} decoders verified.")


def check_cuda_and_bnb() -> None:
    print("[2/4] Checking PyTorch CUDA & bitsandbytes...")
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA is not available.")
    name = torch.cuda.get_device_name(0)
    cap = torch.cuda.get_device_capability(0)
    free_b, total_b = torch.cuda.mem_get_info(0)
    print(
        f"  GPU: {name} (sm_{cap[0]}{cap[1]}), VRAM free: "
        f"{free_b / 1024**3:.2f} / {total_b / 1024**3:.2f} GiB"
    )
    a = torch.randn(64, 64, device="cuda", dtype=torch.bfloat16)
    b = torch.randn(64, 64, device="cuda", dtype=torch.bfloat16)
    _ = (a @ b).sum().item()

    import bitsandbytes as bnb  # noqa: F401

    lin4 = bnb.nn.Linear4bit(64, 64, bias=False, compute_dtype=torch.bfloat16, quant_type="nf4").to("cuda")
    _ = lin4(torch.randn(2, 64, device="cuda", dtype=torch.bfloat16))
    print("  OK: bf16 CUDA matmul and bitsandbytes Linear4bit forward passed.")


def run_tahoe_test(mode: str, model_dir: Path) -> dict:
    print(f"[3/4] Testing offline model load & Tahoe Panobinostat inference (mode={mode})...")
    if torch.cuda.is_available():
        torch.cuda.reset_peak_memory_stats()
    t0 = time.time()
    model, tokenizer, active_mode = load_model_and_tokenizer(model_dir=model_dir, mode=mode)
    load_s = time.time() - t0
    dev_map = getattr(model, "hf_device_map", None)
    if dev_map:
        devs = sorted({str(v) for v in dev_map.values()})
        print(f"  Loaded in {load_s:.1f}s (mode={active_mode}, devices={devs})")
    else:
        print(f"  Loaded in {load_s:.1f}s (mode={active_mode})")

    controls_all = load_local_json(model_dir, "controls_sample.json")
    t1 = time.time()
    text, pred_expr, pred_lfc, genes = predict(
        model=model,
        tokenizer=tokenizer,
        dataset="tahoe",
        perturbation_text=(
            "Drug name: Panobinostat\n"
            "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
            "Concentration: 0.5 uM"
        ),
        cell_idx=0,
        max_new_tokens=64,
        model_dir=model_dir,
        controls_all=controls_all,
    )
    gen_s = time.time() - t1

    gene_to_idx = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(text, gene_to_idx)
    if not (up or down):
        raise RuntimeError(f"Model output contained no valid +GENE/-GENE tokens: {text!r}")
    if not np.all(np.isfinite(pred_expr)) or not np.all(np.isfinite(pred_lfc)):
        raise RuntimeError("Reconstructed vectors contain non-finite values.")
    if np.any(pred_expr < 0):
        raise RuntimeError(f"Predicted expression contains negative values: min={pred_expr.min()}")

    peak_vram_gib = (
        torch.cuda.max_memory_allocated() / 1024**3 if torch.cuda.is_available() else 0.0
    )
    print(f"  Generated + decoded in {gen_s:.1f}s, peak CUDA allocated: {peak_vram_gib:.2f} GiB")
    print(f"  Parsed genes: +{len(up)} / -{len(down)}, output preview: {text[:160]}")
    print(f"  pred_expr shape={pred_expr.shape}, min={pred_expr.min():.4f}, max={pred_expr.max():.4f}")

    del model
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    return {
        "mode": active_mode,
        "load_s": load_s,
        "gen_s": gen_s,
        "peak_vram_gib": peak_vram_gib,
        "up_count": len(up),
        "down_count": len(down),
        "expr_shape": pred_expr.shape,
    }


def check_k562_and_kg(model_dir: Path) -> None:
    print("[4/4] Checking K562 decoder and kg_sentences.json...")
    decoder, mean_deltas = load_decoder("k562", model_dir=model_dir)
    kg = load_local_json(model_dir, "kg_sentences.json")
    assert "MYC" in kg and len(kg["MYC"].strip()) > 0
    assert len(mean_deltas) > 1000
    _ = decoder
    print(f"  OK: k562 decoder loaded ({len(mean_deltas)} genes), MYC KG summary len={len(kg['MYC'])}.")


def main() -> None:
    model_dir = Path(DEFAULT_MODEL_DIR)
    check_model_files(model_dir)
    check_cuda_and_bnb()

    last_err = None
    result = None
    for candidate_mode in ("4bit", "bf16"):
        try:
            result = run_tahoe_test(candidate_mode, model_dir)
            break
        except Exception as exc:
            last_err = exc
            print(f"  WARN: mode={candidate_mode} failed with: {type(exc).__name__}: {exc}")
            gc.collect()
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

    if result is None:
        raise RuntimeError(f"All inference modes failed. Last error: {last_err}")

    check_k562_and_kg(model_dir)
    print("\n=== VERIFICATION PASSED ===")
    print(result)


if __name__ == "__main__":
    main()
