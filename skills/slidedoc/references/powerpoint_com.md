# PowerPoint COM toolbox (implementation module — quarantined)

L1–L3 of this skill are tool-neutral. This module is the Windows PowerPoint COM
implementation: pitfalls proven in production, plus the helper libraries in
`scripts/`. If the target ever changes (pptxgenjs, Canvas), only this module and
the scripts are replaced.

## Session setup

```powershell
try { $app = [Runtime.InteropServices.Marshal]::GetActiveObject("PowerPoint.Application") }
catch { $app = New-Object -ComObject PowerPoint.Application }
$app.Visible = -1
# find by name pattern, open if absent:
$p = $null; foreach ($x in $app.Presentations) { if ($x.Name -like "MyDeck*") { $p = $x } }
if ($p -eq $null) { $p = $app.Presentations.Open($path, 0, 0, 0) }
```

- **Live-edited decks owned by the user**: NEVER call `Save()`; the user saves.
  Before any destructive step, `SaveCopyAs` a timestamped shadow copy.
- **Decks this session created**: `Save()`/`SaveAs()` freely.
- **Sentinel before mutating**: assert slide count AND the target slide's Title
  text; `throw` on mismatch. A script that fires on the wrong deck/slide is the
  costliest failure mode.

## Pitfall list (each has drawn blood)

| Pitfall | Symptom | Rule |
|---|---|---|
| PowerShell vars are case-INsensitive | `$G` (path) silently overwritten by `$g` (shape) → "ComObject has no op_Addition" on iteration 2 | never two names differing only by case; name COM handles `$pic`, `$tbl`, … |
| Comma binds tighter than `+` in arrays | `@("a" + $x, "b")` → element absorbed, next column blank/merged | parenthesize every computed element: `@(("a" + $x), "b")` |
| `Paragraphs(n).Text =` appends a paragraph break | phantom blank lines in bands | build multi-line text as `($lines -join "\`r")` into `.TextRange.Text` once |
| Non-ASCII in .ps1 files | GBK mangling eats quotes → parser crash | scripts pure ASCII; unicode via `[char]0x2212` etc. |
| `Find()` returns `$null` when absent | method call on null | always null-check, log NOT-FOUND |
| Height-scaling wide pictures | figure wider than canvas, panels cut | `LockAspectRatio=-1; Width=880; Left=40` — scale by width |
| Mid-script crash leaves partial shapes | duplicated Kicker/Title, orphan boxes | idempotent scripts: delete by name-prefix first, then rebuild; unique `Name` on every shape |
| Inline `powershell -Command "..."` via bash | `$` stripped by shell | always write a .ps1 file and `-File` it; long scripts via the Write tool (heredocs truncate) |
| `AddPicture` after file moved/renamed | "file not found" mid-run | verify paths before the build loop; on crash, write a resume script from the failed step |
| TwoColorGradient direction | vertical when horizontal intended | `TwoColorGradient(2,1)` for horizontal |
| Table borders API | `Cell(r,c).Borders(1..4)` = left/top/bottom/right | three-line style: hide all, then top(header)=2pt, bottom(header)=1pt, bottom(last row)=2pt |

## Workflow conventions

- One script per page-edit; export the touched page(s) to PNG at the end of every
  script (`$slide.Export(path, "PNG", 1600, 900)`) and LOOK at the render.
- QA renders and scripts live in the session scratchpad, not the project.
- Renumber `PageNum` shapes across the deck after any insert/delete:
  iterate slides, set the shape named `PageNum` to `SlideIndex`.
- Cross-page pointer updates (`p. 36` → `p. 37`) via a `Repl` helper that logs
  found/not-found per slide.

## Libraries

- `scripts/deck_lib.ps1` — dot-source; provides `SD-GetDeck`, `SD-TB` (textbox),
  `SD-Head` (chrome), `SD-KwBand` (3-block labeled band + hairlines), `SD-Chip`,
  `SD-FigW` (width-scaled picture), `SD-ThreeLineTable`, `SD-PipGrid`, `SD-HypBox`,
  `SD-Export`. All shapes get explicit names; all functions are rebuild-safe.
- `scripts/fig_lib.py` — palette constants + `apply_house(ax)`, `row_figure(...)`
  (assemble N-panel row from per-panel csv files), `pip_states(...)` (direction/
  significance/magnitude → color states), `funnel(...)` (selection cascade drawer).
