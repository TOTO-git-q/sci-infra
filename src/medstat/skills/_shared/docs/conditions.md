# Run conditions

Source `scripts/run_record.R` and call `ms_run_start(outdir, prefix, module)` once the output directory is known. It creates `qc/<prefix>_conditions.csv` with `seq,time_utc,module,step_id,analysis_id,condition_class,ms_code,message,call`. An empty file with the header means no recorded conditions. Warnings and errors are observed without being muffled or changing the result; selected messages with `MS_*` codes or numerical trouble wording are also recorded.

Use `ms_step("fit", expr, analysis_id = "model1")` to identify a fitting step. `ms_capture(main())` covers scripts whose work runs inside a function. `ms_run_set_analysis()` sets a default analysis ID. `ms_run_stop()` clears the context in tests. The server reads condition files first and marks `engine_warnings_source` as `file`; if no file exists, it uses console parsing and marks `console_fallback`.
