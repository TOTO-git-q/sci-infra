# Troubleshooting

## Expected harmless console output (not an error)

Third-party packages this module depends on print their own console chatter, interleaved with
this module's own numbered progress lines and QC output. None of the following means the run
failed or a number is wrong - they are listed here because, to a first-time reader, they read
exactly like an error:

- `frailtypack`'s own progress chatter around a joint frailty fit, e.g.:
  ```
  Be patient. The program is computing ...
  The program took 0 seconds
  ```
  printed by `frailtyPenal()` while it fits. This is `frailtypack` narrating its own internal
  iterations, not this module, and its presence or absence says nothing by itself about whether
  the fit converged - a separate `Warning:` line (e.g. "Problem in the loglikelihood computation")
  is what signals a convergence problem, not this chatter.

If a warning's text does not match the pattern above, treat it as worth investigating, not as
expected noise.
