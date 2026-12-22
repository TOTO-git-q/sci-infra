> 分发说明：以下保留上游开发环境示例。路径、环境和启用方式请以压缩包根目录 README.md 为准。

# lit

Code for the three literature libraries (omics methods, vaccine, clinical articles) that run on the host
GT103 under `~/literature`.  Design and the plain-language overview: `D:\research\literature-libraries\DESIGN.md`.
Module contracts: `SPEC.md`, `SPEC2.md`, `SPEC3.md`.

- `python -m lit.migrate_omics|migrate_vaccine|migrate_clinical ...` — import the existing material.
- `python -m lit.migrate_medstat freeze|migrate ...` — fold the old medstat-reference evidence into the
  clinical library (SPEC3): `freeze` snapshots its inputs, `migrate` imports from the snapshot only.
- Extraction prompt versions: `config/extract.json` `library_versions` gives a library its own version,
  else `prompt_version`; the part before "+" names the template (`extract-v2+clinical.3` ->
  `lit/prompts/extract_v2.txt`).  Changing a library's guidance or template bumps that library's entry
  only, so only that library is re-extracted.
- `python -m lit.embed --db libs/<name>.sqlite` — compute missing embeddings (local Ollama, bge-m3).
- `python -m lit.mcp_server --library omics` — MCP stdio query service (`reference_*` tools).
