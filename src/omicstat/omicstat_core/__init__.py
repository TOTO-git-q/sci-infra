"""omicstat kernel: the layered core behind the MCP facades (mcp/server.py, mcp/publication.py).

Layering (a module imports only modules listed above it):

  artifacts  output-tree primitives: safe joins/walkers, hashing, atomic writes,
             artifact classification, QC-table normalization, layout constants
  spec       module registry (skills/omicstat/registry.json) and pipeline DAG
  contract   StudyContract normalization: clinical and omics-native profiles
  review     composable, pure publication review checks
  store      SQLite WAL run store (runs, run_artifacts, review_decisions)
  envelope   the MCP manifest envelope: scanners, warnings, 8 KiB budget
  runner     path guard, argv, engine execution, cancellation, time budget
  lifecycle  stdio-server exit paths (stdin EOF, SIGHUP/SIGTERM, parent death, idle)

artifacts, contract, review and store are standard-library only: engine images
load mcp/publication.py (and through it these modules) without extra packages.
"""
