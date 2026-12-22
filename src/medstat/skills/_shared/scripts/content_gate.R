# Shared M09 display-only producer. No model fitting, RNG, or row-level export.
# The independent Python gate re-reads rendered files and source-cell bindings.
.ms_content_state <- new.env(parent = emptyenv())
.ms_content_state$plots <- list()
ms_content_init <- function(opt, module, outdir, prefix, label_map=NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("MS_MISSING_PACKAGE: jsonlite", call.=FALSE)
  names(opt) <- gsub("_", "-", names(opt), fixed=TRUE)
  raw <- opt[["var-meta"]]
  meta <- list()
  if (!is.null(raw)) {
    if (!startsWith(trimws(raw), "{")) raw <- paste(readLines(raw, warn=FALSE, encoding="UTF-8"), collapse="\n")
    meta <- tryCatch(jsonlite::fromJSON(raw, simplifyVector=FALSE), error=function(e) stop("MS_INVALID_VAR_META: malformed JSON", call.=FALSE))
    if (!is.list(meta) || is.null(names(meta))) stop("MS_INVALID_VAR_META: expected object", call.=FALSE)
    for (v in names(meta)) {
      m <- meta[[v]]
      if (!is.list(m) || !setequal(names(m), c("label","unit","scale")) ||
          !is.character(m$label) || length(m$label)!=1L || !nzchar(trimws(m$label)) ||
          !is.character(m$unit) || length(m$unit)!=1L || !is.numeric(m$scale) ||
          length(m$scale)!=1L || !is.finite(m$scale) || m$scale<=0 || (m$scale!=1 && !nzchar(m$unit)))
        stop("MS_INVALID_VAR_META: each variable requires label, unit and positive finite scale", call.=FALSE)
    }
  }
  labels <- opt[["labels"]] %||% attr(opt,"medstat_labels"); labels_file <- opt[["labels-file"]] %||% attr(opt,"medstat_labels_file"); supplied <- (!is.null(labels) && nzchar(trimws(labels))) || (!is.null(labels_file) && nzchar(trimws(labels_file)))
  if (!is.null(labels) && !is.null(labels_file))
    stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.",call.=FALSE)
  labels_path <- labels_file
  if (is.null(labels_path) && !is.null(labels) && file.exists(labels)) labels_path <- labels
  if (!is.null(label_map)) {
    if (!is.character(label_map) || is.null(names(label_map)) || anyDuplicated(names(label_map)) || anyNA(label_map))
      stop("MS_INVALID_VAR_META: invalid parsed label map",call.=FALSE)
    for (v in intersect(names(label_map),names(meta))) if (label_map[[v]] != meta[[v]]$label)
      stop("MS_INVALID_VAR_META: label map and var-meta disagree",call.=FALSE)
  } else if (!is.null(labels_path)) {
    map <- utils::read.csv(labels_path,stringsAsFactors=FALSE,colClasses="character")
    key <- if ("variable" %in% names(map)) "variable" else "key"
    if (!all(c(key,"label") %in% names(map)) || anyDuplicated(map[[key]]) || anyNA(map[[key]]) || anyNA(map$label))
      stop("MS_INVALID_VAR_META: invalid label file",call.=FALSE)
    for (i in seq_len(nrow(map))) if (map[[key]][i] %in% names(meta) && map$label[i] != meta[[map[[key]][i]]]$label)
      stop("MS_INVALID_VAR_META: label file and var-meta disagree",call.=FALSE)
  } else if (!is.null(labels)) {
    pairs <- strsplit(labels, ";", fixed=TRUE)[[1]]
    for (pair in pairs) {
      kv <- strsplit(pair,"=",fixed=TRUE)[[1]]
      if (length(kv)>=2L && kv[1] %in% names(meta) && trimws(paste(kv[-1],collapse="=")) != meta[[kv[1]]]$label)
        stop("MS_INVALID_VAR_META: --labels and --var-meta disagree", call.=FALSE)
    }
  }
  keys <- c("vars","strata","exposure","outcome","covars","predictors","score","reference","score-col","reference-col","group","model1","model2","model3",
    "time","event","status","covariates","confounders","mediator","mediators","items","indicators",
    "exposure-a","exposure-b","treatment","treated","modifier","modifiers","covariate","metareg",
    "left","right","time-var","cycle-var","season-var","weights","terminal-event",
    "arm-col","door-col","dafx-col","death-col","radar-col","rater-cols","rater-col","rating-col",
    "method-a-col","method-b-col","exposure-col","outcome-col")
  variables <- unique(unlist(lapply(opt[intersect(keys,names(opt))], function(v) trimws(strsplit(v,",",fixed=TRUE)[[1]]))))
  variables <- variables[nzchar(variables)]
  # Aggregate-only modules have no dataset-column switches. Their caller must
  # still explicitly identify the measured quantities through var-meta.
  if (!length(variables) && length(meta)) variables <- names(meta)
  .ms_content_state$module <- module; .ms_content_state$outdir <- outdir; .ms_content_state$prefix <- prefix
  .ms_content_state$meta <- meta; .ms_content_state$supplied <- supplied
  .ms_content_state$variables <- variables; .ms_content_state$options <- opt
  .ms_content_state$figure_role_inputs <- list()
  .ms_content_state$plots <- list(); .ms_content_state$reader_headers <- list(); .ms_content_state$table_notes <- list(); .ms_content_state$table_layouts <- list(); .ms_content_state$levels <- list(); .ms_content_state$levels_verified <- FALSE; .ms_content_state$knol <- NULL
  invisible(TRUE)
}
ms_content_label <- function(v, contrast=FALSE) {
  m <- .ms_content_state$meta[[v]]
  if (is.null(m)) return(v)
  unit <- if (!nzchar(m$unit)) "" else if (contrast && m$scale!=1) paste0(" (per ",m$scale," ",m$unit,")") else paste0(" (",m$unit,")")
  paste0(m$label,unit)
}
ms_content_model_levels <- function(fit, variable) {
  # Use the fitted model's levels, never infer completeness from surviving rows.
  levels <- tryCatch(fit$xlevels[[variable]], error=function(e) NULL)
  if (is.null(levels)) levels <- tryCatch(levels(stats::model.frame(fit)[[variable]]), error=function(e) NULL)
  if (is.null(levels)) {
    at <- tryCatch(match(variable,fit$Design$name),error=function(e) NA_integer_)
    if (length(at)==1L && !is.na(at) && fit$Design$assume[at]=="category") levels <- fit$Design$parms[[variable]]
  }
  if (length(levels)) .ms_content_state$levels[[variable]] <- as.list(levels)
  invisible(NULL)
}
ms_content_ggsave <- function(filename, plot=ggplot2::last_plot(), ..., variables=NULL,
                             reference=NULL) {
  active <- length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied)
  if (!inherits(plot,"ggplot") || inherits(plot,"patchwork")) {
    # Compound/grid plots require their own layer adapter. Preserve them and block
    # missing evidence rather than guessing an interval from only one panel.
    ggplot2::ggsave(filename,plot=plot,...)
    return(invisible(filename))
  }
  if(is.null(variables)) variables <- attr(plot,"content_variables")
  structural <- grepl("flow|design_schematic|mediation_dag|path_diagram",filename) &&
    all(vapply(plot$layers,function(x)class(x$geom)[1] %in% c("GeomLabel","GeomText","GeomSegment","GeomRect","GeomCurve","GeomPath"),logical(1))) &&
    inherits(plot$theme$axis.title,"element_blank")
  if(structural) variables <- character()
  caption_details <- attr(plot,"content_caption_details") %||% character()
  original <- plot$labels
  if(ms_content_p1_active() && .ms_content_state$module=="its-analysis") {
    outcome <- .ms_content_state$options$outcome
    if(!is.null(outcome) && outcome %in% names(.ms_content_state$meta)) original$y <- ms_content_label(outcome)
  }
  if(ms_content_p1_active() && .ms_content_state$module=="hierarchical-endpoints" && grepl("door_distribution",filename,fixed=TRUE)) {
    door <- .ms_content_state$options[["door-col"]]; arm <- .ms_content_state$options[["arm-col"]]
    if(!is.null(door)) {fs <- plot$scales$get_scales("fill");if(!is.null(fs)){fs<-fs$clone();fs$name<-ms_content_label(door);plot<-plot+fs}}
    if(!is.null(arm)) original$x <- ms_content_label(arm)
  }
  if(ms_content_p1_active()) {
    focus <- switch(.ms_content_state$module,
      "self-controlled"=.ms_content_state$options$event,
      "propensity-score"=.ms_content_state$options$treatment,
      "recurrent-events"=.ms_content_state$options$event,
      "meta-engine"=if("outcome" %in% names(.ms_content_state$meta)) "outcome" else NULL,
      "mendelian-randomization"=if("outcome" %in% names(.ms_content_state$meta)) "outcome" else NULL,
      "dta-meta"=if("index_test" %in% names(.ms_content_state$meta)) "index_test" else NULL,
      NULL)
    if(!is.null(focus) && focus %in% names(.ms_content_state$meta) && grepl("forest|mcf|km|sroc|scatter|funnel|leave_one_out|sensitivity_overview|event_distribution|ps_overlap|weight_distribution",filename)) {
      xs <- plot$scales$get_scales("x")
      current <- if(!is.null(xs) && is.character(xs$name)) xs$name else original$x
      value <- paste(c(current,ms_content_label(focus)),collapse="\n")
      original$x <- value
      if(!is.null(xs)){xs<-xs$clone();xs$name<-value;plot<-plot+xs}
    }
  }
  if (active && is.null(variables)) {
    focus <- if (.ms_content_state$module=="cpm-pipeline") .ms_content_state$options$outcome else
      if (.ms_content_state$module=="diagnostic-accuracy") .ms_content_state$options$score else NULL
    if (!is.null(focus) && focus %in% names(.ms_content_state$meta)) {
      variables <- focus
      original$y <- paste0(original$y %||% "Estimate", "\n", ms_content_label(focus))
    }
  }
  if (active) {
    replace <- ms_content_text
    # Original-unit tick labels preserve plot coordinates and fitted estimates.
    exposure <- .ms_content_state$options$exposure
    if (!is.null(exposure) && exposure %in% names(.ms_content_state$meta) &&
        .ms_content_state$meta[[exposure]]$scale != 1 && .ms_content_state$module=="rcs-analysis") {
      multiplier <- .ms_content_state$meta[[exposure]]$scale
      label_ticks <- local({s <- multiplier; function(x) format(x*s,trim=TRUE,scientific=FALSE)})
      xs <- plot$scales$get_scales("x")
      if (is.null(xs)) plot <- plot + ggplot2::scale_x_continuous(labels=label_ticks)
      else {xs <- xs$clone(); xs$labels <- label_ticks;plot <- plot+xs}
    }
    ys <- plot$scales$get_scales("y")
    if (!is.null(ys) && is.numeric(ys$breaks) && length(ys$breaks)>8L) {
      # Thin only tick labels/gridlines; never limits, transforms, data or intervals.
      keep <- unique(c(round(seq(1,length(ys$breaks),length.out=7L)),which(ys$breaks==1)))
      ys <- ys$clone()
      if (is.atomic(ys$labels) && length(ys$labels)==length(ys$breaks)) ys$labels <- ys$labels[keep]
      ys$breaks <- ys$breaks[keep];plot <- plot+ys
    }
    plot <- plot + ggplot2::labs(title=NULL, subtitle=NULL, caption=NULL,
      x=replace(original$x), y=replace(original$y), colour=replace(original$colour), fill=replace(original$fill))
  }
  ggplot2::ggsave(filename, plot=plot, ...)
  .restore_rng <- ms_content_rng_checkpoint()
  on.exit(.restore_rng(),add=TRUE)
  if (ms_content_p1_active() && grepl("\\.png$",filename,ignore.case=TRUE)) {
    pair <- sub("\\.png$",".pdf",filename,ignore.case=TRUE)
    opts <- list(...);opts$device <- grDevices::cairo_pdf
    do.call(ggplot2::ggsave,c(list(filename=pair,plot=plot),opts))
  }
  root <- normalizePath(.ms_content_state$outdir, winslash="/", mustWork=TRUE)
  path <- normalizePath(filename,winslash="/",mustWork=TRUE)
  if (!startsWith(path,paste0(root,"/"))) stop("MS_CONTENT_PATH: figure outside run",call.=FALSE)
  rel <- substring(path,nchar(root)+2L)
  stem <- sub("\\.(pdf|png)$","",rel,ignore.case=TRUE)
  captured <- ms_content_interval_layers(plot)
  intervals <- captured$intervals;geoms <- captured$geoms
  interval_path <- NULL
  if (length(intervals)) {
    dir.create(file.path(root,"qc"),showWarnings=FALSE,recursive=TRUE)
    interval_path <- paste0("qc/",gsub("[^A-Za-z0-9]","-",stem),"-intervals.csv")
    utils::write.csv(do.call(rbind,intervals),file.path(root,interval_path),row.names=FALSE)
  }
  # Manual scale names carry legends even when plot$labels has no entry.
  scale_names <- unlist(lapply(plot$scales$scales,function(s) if(is.character(s$name)) s$name else NULL))
  # Covariate names may live on discrete ticks rather than axis titles (love
  # plots, forest rows). Inspect the actual grob text before binding variables.
  rendered_text <- character()
  visit_text <- function(g) {
    if(inherits(g,"text")) rendered_text <<- c(rendered_text,as.character(g$label))
    if(!is.null(g$children)) for(child in g$children) visit_text(child)
    if(!is.null(g$grobs)) for(child in g$grobs) visit_text(child)
  }
  visit_text(ggplot2::ggplotGrob(plot))
  text <- paste(c(unlist(plot$labels[vapply(plot$labels,is.character,logical(1))]),scale_names,rendered_text),collapse=" ")
  if (is.null(variables)) variables <- ms_content_variables(text)
  if (is.null(reference)) {
    lines <- character()
    for (layer in plot$layers) {
      geom <- class(layer$geom)[1]; data <- layer$data
      if (!is.data.frame(data)) next
      if (geom %in% c("GeomHline","GeomVline")) {
        axis <- if(geom=="GeomHline") "y" else "x"; key <- paste0(axis,"intercept")
        values <- unique(data[[key]])
        if (axis=="x" && .ms_content_state$module=="rcs-analysis") {
          m <- .ms_content_state$meta[[.ms_content_state$options$exposure]]
          if (!is.null(m)) values <- values*m$scale
        }
        if(length(values)) lines <- c(lines,paste0("Reference line at ",axis," = ",paste(format(values,trim=TRUE),collapse=", "),"."))
      }
      if (geom=="GeomAbline" && all(c("intercept","slope") %in% names(data)))
        lines <- c(lines,paste0("Comparison line: intercept ",format(data$intercept[1],trim=TRUE),", slope ",format(data$slope[1],trim=TRUE),"."))
    }
    reference <- if(length(lines)) paste(unique(lines),collapse=" ") else "Absolute estimates are displayed; no relative-effect reference line is drawn."
  }
  .ms_content_state$plots[[stem]] <- list(stem=stem, variables=as.list(variables),
    plot_title=plot$labels$title %||% "", plot_caption=plot$labels$caption %||% "",
    caption_details=as.list(caption_details),
    interval_geoms=as.list(unique(geoms)), interval_path=interval_path,
    estimate_drawn=TRUE,
    estimate_line_drawn=any(vapply(plot$layers,function(x) class(x$geom)[1] %in% c("GeomAbline","GeomSmooth","GeomLine","GeomPath"),logical(1))),
    reference=reference, axis_variables_verified=structural)
  invisible(filename)
}
ms_content_finish <- function() {
  root <- .ms_content_state$outdir
  dir.create(file.path(root,"qc"),showWarnings=FALSE,recursive=TRUE)
  role_path <- NULL
  if(length(.ms_content_state$figure_role_inputs)) {
    role_path <- paste0("provenance/",.ms_content_state$prefix,"_figure_role_inputs.json")
    dir.create(file.path(root,"provenance"),recursive=TRUE,showWarnings=FALSE)
    jsonlite::write_json(list(schema_version="medstat.figure-role-inputs.v1",
      module=.ms_content_state$module,inputs=.ms_content_state$figure_role_inputs),
      file.path(root,role_path),auto_unbox=TRUE,pretty=TRUE,null="null",digits=NA)
  }
  context <- list(schema_version="medstat.content-capture.v1", module=.ms_content_state$module,
    figure_role_inputs_path=role_path,
    model_description=ms_content_model_description(),
    table_description=ms_content_table_description(),
    count_unit=ms_content_count_unit(),
    confidence_level=as.numeric(.ms_content_state$options[["confidence-level"]] %||% .ms_content_state$options[["conf-level"]] %||% (1-as.numeric(.ms_content_state$options$alpha %||% "0.05"))),
    legacy_description=switch(.ms_content_state$module,
      "baseline-table"="Descriptive summaries and the declared comparison tests.",
      "assoc-workflow"=paste(.ms_content_state$options$model %||% "Association", "regression with declared adjustment sets."),
      "rcs-analysis"=paste("Restricted cubic spline",.ms_content_state$options$model %||% "regression", "model."),
      "cpm-pipeline"=if (identical(.ms_content_state$options$task,"prognostic")) "Cox prediction model." else "Logistic prediction model.",
      "diagnostic-accuracy"="Diagnostic accuracy with the declared reference standard and bootstrap interval method.",
      "descriptive-distribution"="Prespecified aggregate distribution summaries with the declared bootstrap method."),
    journal=.ms_content_state$options$journal %||% "generic", prefix=.ms_content_state$prefix, outcome_variable=.ms_content_state$options$outcome, exposure_variable=.ms_content_state$options$exposure, labels_supplied=.ms_content_state$supplied,
    required_variables=as.list(.ms_content_state$variables),var_meta=.ms_content_state$meta,
    plots=unname(.ms_content_state$plots), reader_headers=.ms_content_state$reader_headers, table_notes=.ms_content_state$table_notes, table_layouts=.ms_content_state$table_layouts, model_levels=.ms_content_state$levels,
    level_labels=if (!is.null(.ms_content_state$options[["level-labels"]])) lapply(parse_level_labels(.ms_content_state$options[["level-labels"]]), as.list) else NULL,
    model_levels_verified=isTRUE(.ms_content_state$levels_verified),knol=.ms_content_state$knol,
    adjustment_variables=as.list(unique(trimws(unlist(lapply(.ms_content_state$options[intersect(c("covars","model1","model2","model3","confounders","covariates","covars-b"),names(.ms_content_state$options))],function(x)strsplit(x,",",fixed=TRUE)[[1]]))))))
  path <- file.path(root,"qc",paste0(.ms_content_state$prefix,"_content_capture.json"))
  jsonlite::write_json(context,path,auto_unbox=TRUE,pretty=TRUE,null="null",na="null",digits=NA)
  # Runtime pin is supplied by the installation; no downloads or package install.
  python <- Sys.getenv("MEDSTAT_PUBLICATION_PYTHON", unset=Sys.which("python3"))
  script <- normalizePath(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])),"..","..","..","mcp","content_gate_cli.py"),mustWork=TRUE)
  if (!nzchar(python)) stop("MS_CONTENT_GATE_UNAVAILABLE: Python runtime required",call.=FALSE)
  status <- system2(python,c(shQuote(script),"--outdir",shQuote(normalizePath(root)),"--capture",shQuote(normalizePath(path))))
  if (!identical(status,0L)) stop("MS_CONTENT_GATE_UNAVAILABLE: shared gate failed",call.=FALSE)
  invisible(TRUE)
}

ms_content_descdist_plots <- function(result, directory, prefix, labels) {
  if (!isTRUE(result$spec$make_figures)) return(list(files=list(),withheld=list(list(reason="disabled_in_spec"))))
  if (!requireNamespace("ggplot2",quietly=TRUE)) stop("MS_MISSING_PACKAGE: ggplot2",call.=FALSE)
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  d <- result$metrics
  outcome <- result$spec$outcome; group <- result$spec$group
  m <- .ms_content_state$meta[[outcome]]
  scale <- if (is.null(m)) 1 else m$scale
  display <- function(x) vapply(as.character(x),function(k) if (k %in% names(labels)) labels[[k]] else k,character(1))
  d$display_group <- display(d$group)
  # The display copy is converted; result$metrics and its CSV are unchanged.
  convert <- !d$statistic %in% c("cdf","proportion","proportion_difference","smd")
  for (v in c("estimate","ci_lower","ci_upper")) d[[v]][convert] <- d[[v]][convert]*scale
  files <- list(); withheld <- list()
  save <- function(g,stem,type,reference) {
    for (ext in c("pdf","png")) {
      path <- file.path(directory,paste0(prefix,"_",stem,".",ext))
      ms_content_ggsave(path,g,width=7,height=5,dpi=150,variables=outcome,reference=reference)
      files[[length(files)+1L]] <<- list(path=paste0("figures/",basename(path)),figure_type=type,
        min_cell_n=result$spec$min_cell_n,individual_points=FALSE)
    }
  }
  qstat <- if (any(d$statistic=="quantile_difference")) "quantile_difference" else "quantile"
  q <- d[d$statistic==qstat & is.finite(d$estimate),,drop=FALSE]
  if(nrow(q) && any(table(q$group)>=2L)) {
    g <- ggplot2::ggplot(q,ggplot2::aes(x=grid,y=estimate,colour=display_group,fill=display_group))+
      ggplot2::geom_ribbon(ggplot2::aes(ymin=ci_lower,ymax=ci_upper),alpha=.15,colour=NA)+
      ggplot2::geom_line()+ggplot2::labs(x="Prespecified probability",y=ms_content_label(outcome),
        colour=if(is.null(group)) "Group" else ms_content_label(group),fill=if(is.null(group)) "Group" else ms_content_label(group))+
      ggplot2::theme_bw(base_size=11)+ggplot2::theme(legend.position="bottom")
    save(g,"quantile_grid","quantile_grid_curve",if(qstat=="quantile_difference") "Zero denotes no difference from the prespecified reference group." else "Quantiles are shown on the prespecified probability grid.")
  } else withheld[[length(withheld)+1L]] <- list(reason="fewer_than_two_releasable_grid_points")
  means <- d[d$statistic %in% c("mean","proportion") & is.finite(d$estimate),,drop=FALSE]
  if(nrow(means)) {
    g <- ggplot2::ggplot(means,ggplot2::aes(x=display_group,y=estimate))+
      ggplot2::geom_col(fill="#00798c")+ggplot2::geom_errorbar(ggplot2::aes(ymin=ci_lower,ymax=ci_upper),width=.15)+
      ggplot2::labs(x=if(is.null(group)) "Group" else ms_content_label(group),y=ms_content_label(outcome))+
      ggplot2::theme_bw(base_size=11)
    save(g,"group_summary","grouped_bar","Bars start at zero; intervals represent the specified bootstrap confidence level.")
  } else withheld[[length(withheld)+1L]] <- list(reason="no_releasable_group_summary")
  list(files=files,withheld=withheld)
}

# Existing forestploter grobs retain their CI primitives and point estimates.
# Only the caller's title/footnote arguments are removed for the reader image.
ms_content_save_forest <- function(x, path, effects, variables, reference) {
  if (grepl("\\.pdf$", path, ignore.case = TRUE) && isTRUE(unname(capabilities("cairo")))) {
    # The default pdf() device cannot draw glyphs outside Latin-1 and writes ">=" for the real sign, so the
    # M-09 text audit would no longer recognise a subgroup level label such as "age 65 years or more".
    ggplot2::ggsave(path, plot = x$plot, width = x$width_in, height = x$height_in, dpi = 300, limitsize = FALSE,
                    bg = "white", device = grDevices::cairo_pdf)
  } else save_forest(x,path)
  ms_content_record_forest(x,path,effects,variables,reference)
}
ms_content_record_forest <- function(x, path, effects, variables, reference) {
  root <- normalizePath(.ms_content_state$outdir,winslash="/",mustWork=TRUE)
  full <- normalizePath(path,winslash="/",mustWork=TRUE)
  if (!startsWith(full,paste0(root,"/"))) stop("MS_CONTENT_PATH: figure outside run",call.=FALSE)
  rel <- substring(full,nchar(root)+2L);stem <- sub("\\.(pdf|png)$","",rel,ignore.case=TRUE)
  ok <- is.finite(effects$estimate)&is.finite(effects$ci_low)&is.finite(effects$ci_high)
  interval_path <- paste0("qc/",gsub("[^A-Za-z0-9]","-",stem),"-intervals.csv")
  dir.create(file.path(root,"qc"),showWarnings=FALSE,recursive=TRUE)
  utils::write.csv(data.frame(low=effects$ci_low[ok],high=effects$ci_high[ok]),file.path(root,interval_path),row.names=FALSE)
  ci_drawn <- any(grepl("^ci-",x$plot$layout$name))
  active <- length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied)
  .ms_content_state$plots[[stem]] <- list(stem=stem,variables=as.list(variables),
    plot_title=if(active) "" else "Producer title not audited",plot_caption=if(active) "" else "Producer caption not audited",
    interval_geoms=if(ci_drawn) list("forest_interval") else list(),interval_path=interval_path,
    estimate_drawn=TRUE,reference=reference)
  invisible(path)
}

# Optional P1 display hooks are inert in standalone/shared tests and legacy runs.
ms_content_p1_active <- function() {
  length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied) &&
    !.ms_content_state$module %in% c("baseline-table","assoc-workflow","rcs-analysis",
      "cpm-pipeline","descriptive-distribution","diagnostic-accuracy")
}
ms_content_text <- function(text) {
  if(is.null(text) || !is.character(text)) return(text)
  vapply(text,function(value) {
    if(is.na(value)) return(NA_character_)
    saved <- character()
    protect <- function(value,pattern,replacement,fixed=TRUE) {
      token <- paste0("ZZMSLABEL",length(saved)+1L,"ZZ")
      saved[token] <<- replacement
      if(fixed) gsub(pattern,token,value,fixed=TRUE) else gsub(pattern,token,value,perl=TRUE)
    }
    # Protect already readable labels first. Raw identifiers must never rewrite
    # another label's words (e.g. status -> Death inside Smoking status).
    ordered <- names(.ms_content_state$meta)[order(vapply(.ms_content_state$meta,function(m)nchar(m$label),integer(1)),decreasing=TRUE)]
    for(v in ordered) {
      m <- .ms_content_state$meta[[v]];display <- ms_content_label(v)
      if(nzchar(m$unit)) value <- protect(value,display,display)
      value <- protect(value,m$label,display)
    }
    for(v in ordered) value <- protect(value,paste0("(?<![A-Za-z0-9_])\\Q",v,"\\E(?![A-Za-z0-9_])"),ms_content_label(v),FALSE)
    known <- c(mean_diff="Mean difference",log_odds="Log odds",risk_diff="Risk difference",hazard_ratio="Hazard ratio",odds_ratio="Odds ratio",risk_ratio="Risk ratio")
    for(key in names(known)) value <- gsub(paste0("(?<![A-Za-z0-9_])\\Q",key,"\\E(?![A-Za-z0-9_])"),known[[key]],value,perl=TRUE)
    for(token in names(saved)) value <- gsub(token,saved[[token]],value,fixed=TRUE)
    value
  },character(1),USE.NAMES=FALSE)
}

ms_content_model_description <- function() {
  descriptions <- c(
    "baseline-table"="Descriptive summaries and declared comparison tests",
    "assoc-workflow"="Regression with declared adjustment sets",
    "rcs-analysis"="Restricted cubic spline regression",
    "cpm-pipeline"="Prediction model with declared validation method",
    "diagnostic-accuracy"="Diagnostic accuracy against the declared reference standard",
    "descriptive-distribution"="Aggregate distribution summaries with declared interval method",
    "agreement"="Agreement or reliability analysis using the declared coefficient and interval method",
    "hierarchical-endpoints"="Declared hierarchical endpoint analysis; pairwise comparisons are not person-time",
    "causal-mediation"="Mediation analysis with declared outcome model and interval method",
    "competing-risks"="Competing-risk analysis with declared cause-specific and subdistribution models",
    "corr-structure"="Correlation, reliability and factor-structure analysis",
    "did-analysis"="Difference-in-differences analysis with declared comparison and variance method",
    "dose-response-meta"="Dose-response meta-analysis with declared trend and covariance model",
    "dta-meta"="Diagnostic-test-accuracy meta-analysis",
    "interaction-analysis"="Interaction analysis on the declared effect scale",
    "interval-censored-survival"="Interval-censored survival analysis with declared interval method",
    "its-analysis"="Interrupted time-series analysis with declared trend and seasonality",
    "latent-class"="Latent-class analysis with the declared number of classes",
    "longitudinal-change"="Longitudinal model with declared fixed and random effects",
    "mendelian-randomization"="Mendelian-randomization analysis using the declared instruments and estimators",
    "meta-engine"="Meta-analysis using the declared effect measure and pooling method",
    "missing-data"="Missing-data analysis with the declared imputation and pooling method",
    "network-meta"="Network meta-analysis using the declared comparison model",
    "ordinal-regression"="Ordinal regression using the declared link and adjustment sets",
    "propensity-score"="Propensity-score analysis with the declared estimand and adjustment method",
    "quantile-regression"="Quantile regression with declared probabilities and interval method",
    "recurrent-events"="Recurrent-event analysis using the declared counting-process models",
    "sample-size"="Sample-size or power calculation under the declared design assumptions",
    "self-controlled"="Self-controlled analysis with declared observation and risk windows",
    "survey-design"="Survey-design and sample-weight assessment",
    "survival-nonph"="Survival analysis using the declared estimand and interval method",
    "target-trial"="Target-trial analysis under the declared protocol and weighting strategy",
    "time-dependent-exposure"="Time-dependent exposure analysis under the declared event process",
    "trend-analysis"="Trend analysis using the declared time and adjustment model")
  unname(descriptions[[.ms_content_state$module]])
}
ms_content_table_description <- function() {
  # These are descriptive titles, not filenames or internal module names.
  sub(" with.*$", "", sub(" using.*$", "", ms_content_model_description()))
}
ms_content_count_unit <- function() {
  if (.ms_content_state$module %in% c("meta-engine","network-meta","dta-meta","dose-response-meta")) return("studies")
  if (.ms_content_state$module=="mendelian-randomization") return("instruments")
  "analysis units"
}

ms_content_fitted_levels <- function(fit, variable_map=NULL) {
  xlevels <- tryCatch(fit$xlevels,error=function(e) NULL)
  if (is.null(xlevels)) {
    frame <- tryCatch(stats::model.frame(fit),error=function(e) NULL)
    if (!is.null(frame)) xlevels <- lapply(frame[vapply(frame,is.factor,logical(1))],levels)
  }
  if (is.null(xlevels)) return(invisible(FALSE))
  for (key in names(xlevels)) {
    original <- key
    if (!is.null(variable_map) && all(c("id","var") %in% names(variable_map))) {
      i <- match(key,variable_map$id)
      if(!is.na(i)) original <- as.character(variable_map$var[i])
    }
    if(original %in% .ms_content_state$variables && length(xlevels[[key]]))
      .ms_content_state$levels[[original]] <- as.list(xlevels[[key]])
  }
  .ms_content_state$levels_verified <- TRUE
  invisible(TRUE)
}

# Base-graphics confidence primitives. Only call these at existing confidence-
# interval draw sites, never for a percentile range, histogram, or balance line.
ms_content_ci_polygon <- function(x, low, high, ...) {
  graphics::polygon(c(x,rev(x)),c(low,rev(high)),...)
  if (ms_content_p1_active()) {
    ok <- is.finite(low)&is.finite(high)
    .ms_content_state$base_intervals[[length(.ms_content_state$base_intervals)+1L]] <- data.frame(low=low[ok],high=high[ok])
  }
  invisible(NULL)
}
ms_content_ci_segments <- function(low, high, y, transform=identity, ...) {
  graphics::segments(transform(low),y,transform(high),y,...)
  if (ms_content_p1_active()) {
    ok <- is.finite(low)&is.finite(high)
    .ms_content_state$base_intervals[[length(.ms_content_state$base_intervals)+1L]] <- data.frame(low=low[ok],high=high[ok])
  }
  invisible(NULL)
}
ms_content_variables <- function(text) {
  names(.ms_content_state$meta)[vapply(.ms_content_state$meta,function(m)grepl(m$label,paste(text,collapse=" "),fixed=TRUE),logical(1))]
}
ms_content_base_save <- function(png_path,pdf_path,draw,width=8,height=5.6,res=300) {
  close_draw <- function() {
    on.exit(grDevices::dev.off(),add=TRUE)
    .ms_content_state$base_intervals <- list()
    draw()
  }
  grDevices::png(png_path,width=width*res,height=height*res,res=res,bg="white",
    type=if(capabilities("cairo")) "cairo" else "windows")
  close_draw()
  if(capabilities("cairo")) grDevices::cairo_pdf(pdf_path,width=width,height=height,bg="white")
  else grDevices::pdf(pdf_path,width=width,height=height,bg="white",onefile=FALSE)
  close_draw()
  root <- normalizePath(.ms_content_state$outdir,winslash="/",mustWork=TRUE)
  full <- normalizePath(png_path,winslash="/",mustWork=TRUE)
  if(!startsWith(full,paste0(root,"/"))) stop("MS_CONTENT_PATH: base figure outside run",call.=FALSE)
  stem <- sub("\\.png$","",substring(full,nchar(root)+2L),ignore.case=TRUE)
  intervals <- .ms_content_state$base_intervals; interval_path <- NULL
  if(length(intervals) && sum(vapply(intervals,nrow,integer(1)))>0L) {
    interval_path <- paste0("qc/",gsub("[^A-Za-z0-9]","-",stem),"-intervals.csv")
    dir.create(file.path(root,"qc"),recursive=TRUE,showWarnings=FALSE)
    utils::write.csv(do.call(rbind,intervals),file.path(root,interval_path),row.names=FALSE)
  }
  .ms_content_state$plots[[stem]] <- list(stem=stem,
    variables=as.list(attr(draw,"content_variables") %||% character()),
    axis_variables_verified=isTRUE(attr(draw,"content_axis_variables_verified")),
    plot_title=attr(draw,"content_title") %||% "Producer title not audited",
    plot_caption=attr(draw,"content_caption") %||% "Producer caption not audited",
    caption_details=as.list(attr(draw,"content_caption_details") %||% character()),
    interval_geoms=if(is.null(interval_path)) list() else list("base_confidence_interval"),
    interval_path=interval_path,estimate_drawn=TRUE,
    reference=attr(draw,"content_reference") %||% "Reference description unavailable")
  invisible(c(png_path,pdf_path))
}

# Extra previews and layer inspection must not move the RNG beyond the original
# save call: a later bootstrap/parallel analysis must see the same RNG stream.
ms_content_rng_checkpoint <- function() {
  present <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  seed <- if(present) get(".Random.seed",envir=.GlobalEnv,inherits=FALSE) else NULL
  function() {
    if(present) assign(".Random.seed",seed,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
    invisible(NULL)
  }
}

ms_content_ci_arrows <- function(x,low,high,...) {
  graphics::arrows(x,low,x,high,...)
  if(ms_content_p1_active()) {
    ok <- is.finite(low)&is.finite(high)
    .ms_content_state$base_intervals[[length(.ms_content_state$base_intervals)+1L]] <- data.frame(low=low[ok],high=high[ok])
  }
  invisible(NULL)
}

# Bind native grid forest intervals only when actual rendered native-coordinate
# line/diamond endpoints match the fitted aggregate confidence limits. Reference
# lines, plot borders and prediction ranges cannot establish CI evidence.
ms_content_grid_ci_bounds <- function(grob,expected) {
  expected <- expected[is.finite(expected$low)&is.finite(expected$high),,drop=FALSE]
  found <- list()
  visit <- function(g) {
    if((inherits(g,"lines")||inherits(g,"polygon")) && !is.null(g$x) &&
       length(g$x)>=2L && all(grid::unitType(g$x)=="native")) {
      x <- as.numeric(g$x); y <- if(is.null(g$y)) numeric() else as.numeric(g$y)
      horizontal <- inherits(g,"lines") && length(x)==2L && length(y)>0L && length(unique(y))==1L
      diamond <- inherits(g,"polygon") && length(x)==4L && x[2]==x[4]
      if(horizontal||diamond) {
        low <- min(x);high <- max(x)
        matched <- abs(expected$low-low)<=1e-10*pmax(1,abs(low)) & abs(expected$high-high)<=1e-10*pmax(1,abs(high))
        if(any(matched)) found[[length(found)+1L]] <<- data.frame(low=low,high=high)
      }
    }
    if(!is.null(g$children)) for(child in g$children) visit(child)
    if(!is.null(g$grobs)) for(child in g$grobs) visit(child)
  }
  visit(grob)
  if(length(found)) do.call(rbind,found) else data.frame(low=numeric(),high=numeric())
}
ms_content_record_native_grid <- function(grob,expected,path,reference,transform=identity,title="",caption="") {
  bounds <- ms_content_grid_ci_bounds(grob,expected)
  text <- character()
  visit <- function(g) {
    if(inherits(g,"text")) text <<- c(text,as.character(g$label))
    if(!is.null(g$children)) for(ch in g$children) visit(ch)
    if(!is.null(g$grobs)) for(ch in g$grobs) visit(ch)
  }
  visit(grob)
  root <- normalizePath(.ms_content_state$outdir,winslash="/",mustWork=TRUE)
  full <- normalizePath(path,winslash="/",mustWork=TRUE)
  if(!startsWith(full,paste0(root,"/"))) stop("MS_CONTENT_PATH: native grid outside run",call.=FALSE)
  stem <- sub("\\.(png|pdf)$","",substring(full,nchar(root)+2L),ignore.case=TRUE)
  interval_path <- NULL
  if(nrow(bounds)) {
    bounds$low <- transform(bounds$low);bounds$high <- transform(bounds$high)
    interval_path <- paste0("qc/",gsub("[^A-Za-z0-9]","-",stem),"-intervals.csv")
    utils::write.csv(bounds,file.path(root,interval_path),row.names=FALSE)
  }
  .ms_content_state$plots[[stem]] <- list(stem=stem,variables=as.list(ms_content_variables(text)),
    plot_title=title,plot_caption=caption,interval_geoms=if(nrow(bounds)) list("native_grid_interval") else list(),
    interval_path=interval_path,estimate_drawn=TRUE,reference=reference)
  invisible(path)
}

# A ribbon/error bar is not necessarily a confidence interval: RMST area,
# standard-error bars and interquartile ranges must never establish FT-F04.
# These finite source-field pairs are the suite's reviewed CI conventions.
# Generic bounds/arithmetic need an explicit annotation at the audited draw site.
ms_content_layer_is_ci <- function(plot,layer) {
  declared <- attr(layer,"medstat_confidence_interval")
  if(identical(declared,"bounds")) return(TRUE)
  mapping <- if(isTRUE(layer$inherit.aes)) as.list(plot$mapping) else list()
  own <- as.list(layer$mapping);mapping[names(own)] <- own
  key <- if(!is.null(mapping$ymin)&&!is.null(mapping$ymax)) c("ymin","ymax") else c("xmin","xmax")
  expr <- lapply(mapping[key],function(x)if(rlang::is_quosure(x)) rlang::quo_get_expr(x) else x)
  valid_expr <- function(x) {
    if(is.symbol(x)) return(TRUE)
    if(is.numeric(x)) return(length(x)==1L && is.finite(x))
    if(!is.call(x)) return(FALSE)
    op <- as.character(x[[1]])
    if(op=="$" && length(x)==3L && identical(as.character(x[[2]]),".data")) return(is.symbol(x[[3]]))
    op %in% c("*","/") && length(x)==3L && all(vapply(as.list(x)[-1],valid_expr,logical(1)))
  }
  if(length(expr)!=2L || !all(vapply(expr,valid_expr,logical(1)))) return(FALSE)
  vars <- lapply(expr,function(x)setdiff(all.vars(x),c(".data","mult")))
  if(!all(lengths(vars)==1L)) return(FALSE)
  pairs <- list(c("lo","hi"),c("low","high"),c("lower","upper"),c("ci_low","ci_high"),
    c("ci_lower","ci_upper"),c("conf.low","conf.high"),c("hr_lo","hr_hi"),
    c("cf_lo","cf_hi"),c("level_ci_low","level_ci_high"))
  any(vapply(pairs,function(x)identical(unlist(vars,use.names=FALSE),x),logical(1)))
}

ms_content_interval_layers <- function(plot) {
  built <- ggplot2::ggplot_build(plot)
  intervals <- list(); geoms <- character()
  for(i in seq_along(plot$layers)) {
    geom <- class(plot$layers[[i]]$geom)[1]
    if(geom=="GeomSegment" && identical(attr(plot$layers[[i]],"medstat_confidence_interval"),"horizontal")) {
      d <- built$data[[i]];ok <- is.finite(d$x)&is.finite(d$xend)&is.finite(d$y)&is.finite(d$yend)&d$y==d$yend
      if(any(ok)){intervals[[length(intervals)+1L]]<-data.frame(low=d$x[ok],high=d$xend[ok]);geoms<-c(geoms,"GeomSegmentConfidenceInterval")}
    }
    if (geom %in% c("GeomRibbon","GeomErrorbar","GeomErrorbarh","GeomLinerange","GeomPointrange") && ms_content_layer_is_ci(plot,plot$layers[[i]])) {
      d <- built$data[[i]]; lo <- d$ymin; hi <- d$ymax
      if (is.null(lo)) {lo <- d$xmin; hi <- d$xmax}
      valid <- is.finite(lo)&is.finite(hi)
      if (any(valid)) { intervals[[length(intervals)+1L]] <- data.frame(low=lo[valid],high=hi[valid]);geoms<-c(geoms,geom) }
    }
  }
  list(intervals=intervals,geoms=geoms)
}

# Native grid compounds keep each panel's interval obligation separate: a CI in
# panel A can never make an unbounded estimate in panel B publication-ready.
ms_content_save_grid_panels <- function(path,panels,width,height,res=300) {
  prepare <- function(g,curve=FALSE) {
    if(is.null(g)) return(NULL)
    labs <- g$labels
    title <- labs$title
    if(is.null(title)||!is.character(title)||nchar(title)>12L||grepl("Figure",title)) title <- NULL
    for(axis in c("x","y","colour","fill")) if(is.character(labs[[axis]])) labs[[axis]] <- ms_content_text(labs[[axis]])
    if(curve) {
      event <- .ms_content_state$options$event
      if(!is.null(event) && event %in% names(.ms_content_state$meta)) labs$y <- paste(c(labs$y,ms_content_label(event)),collapse="\n")
    }
    g+ggplot2::labs(title=title,subtitle=NULL,caption=NULL,x=labs$x,y=labs$y,colour=labs$colour,fill=labs$fill)
  }
  panels <- lapply(panels,function(p)list(curve=prepare(p$curve,TRUE),risk=prepare(p$risk)))
  draw <- function() {
    grid::grid.newpage();nc<-length(panels)
    grid::pushViewport(grid::viewport(layout=grid::grid.layout(1,nc)))
    for(j in seq_len(nc)) {
      grid::pushViewport(grid::viewport(layout.pos.row=1,layout.pos.col=j));p<-panels[[j]]
      if(is.null(p$risk)) print(p$curve,vp=grid::viewport()) else {
        grid::pushViewport(grid::viewport(layout=grid::grid.layout(2,1,heights=grid::unit(c(4,1),"null"))))
        print(p$curve,vp=grid::viewport(layout.pos.row=1,layout.pos.col=1))
        print(p$risk,vp=grid::viewport(layout.pos.row=2,layout.pos.col=1));grid::popViewport()
      }
      grid::popViewport()
    }
    grid::popViewport()
  }
  run <- function(pdf=FALSE) {
    if(pdf) grDevices::cairo_pdf(sub("\\.png$",".pdf",path),width=width/res,height=height/res,bg="white")
    else grDevices::png(path,width=width,height=height,res=res,bg="white")
    on.exit(grDevices::dev.off(),add=TRUE);draw()
  }
  run();restore<-ms_content_rng_checkpoint();on.exit(restore(),add=TRUE);run(TRUE)
  intervals<-list();geoms<-character();covered<-logical();text<-character()
  for(p in panels) {
    cap<-ms_content_interval_layers(p$curve)
    intervals<-c(intervals,cap$intervals);geoms<-c(geoms,cap$geoms)
    covered<-c(covered,length(cap$intervals)>0L)
    text<-c(text,unlist(p$curve$labels[vapply(p$curve$labels,is.character,logical(1))]))
  }
  root<-normalizePath(.ms_content_state$outdir,winslash="/",mustWork=TRUE)
  full<-normalizePath(path,winslash="/",mustWork=TRUE)
  if(!startsWith(full,paste0(root,"/")))stop("MS_CONTENT_PATH: compound outside run",call.=FALSE)
  stem<-sub("\\.png$","",substring(full,nchar(root)+2L));interval_path<-NULL
  if(length(intervals)) {
    interval_path<-paste0("qc/",gsub("[^A-Za-z0-9]","-",stem),"-intervals.csv")
    utils::write.csv(do.call(rbind,intervals),file.path(root,interval_path),row.names=FALSE)
  }
  .ms_content_state$plots[[stem]]<-list(stem=stem,variables=as.list(ms_content_variables(text)),
    plot_title="",plot_caption="",interval_geoms=as.list(unique(geoms)),interval_path=interval_path,
    estimate_drawn=TRUE,panel_intervals_covered=as.list(covered),
    reference="Absolute event summaries start at the analysis origin; any relative-effect null is identified in the accompanying estimates table.")
  invisible(path)
}

# grid.grab() forces a redraw and can add a duplicate page to an open PDF.
# Read the existing display list without replaying or mutating the device.
ms_content_current_grid <- function() {
  listing <- grid::grid.ls(print=FALSE,recursive=FALSE)
  nms <- listing$name[listing$type=="grobListing"]
  children <- lapply(nms,function(n)grid::grid.get(n,grep=FALSE))
  children <- children[vapply(children,inherits,logical(1),what="grob")]
  grid::gTree(children=do.call(grid::gList,children))
}

ms_content_nomogram_display <- function(object,outcome) {
  copy <- object
  for(i in seq_along(copy)) {
    axis <- copy[[i]]
    if(!is.list(axis) || !length(axis)) next
    variable <- names(axis)[1]
    m <- .ms_content_state$meta[[variable]]
    if(!is.null(m)) {
      names(copy)[i] <- ms_content_label(variable)
      if(is.numeric(axis[[1]]) && m$scale!=1) axis[[1]] <- axis[[1]]*m$scale
      copy[[i]] <- axis
    }
  }
  info <- attr(copy,"info")
  if(outcome %in% names(.ms_content_state$meta) && length(info$funlabel)) {
    before <- info$funlabel
    after <- paste(before,ms_content_label(outcome),sep="\n")
    names(copy)[match(before,names(copy))] <- after
    info$funlabel <- after;attr(copy,"info") <- info
  }
  copy
}

# Render an existing native/grid diagnostic twice exactly as its legacy saver
# does. No model or plot estimate is recomputed; declarations remain typed.
ms_content_native_pair <- function(draw,png_path,pdf_path,width,height,reference) {
  render <- function(path,pdf=FALSE) {
    old <- grDevices::dev.cur()
    if(pdf) grDevices::cairo_pdf(path,width=width,height=height,bg="white")
    else grDevices::png(path,width=width,height=height,units="in",res=200,bg="white")
    on.exit(if(grDevices::dev.cur()!=old) grDevices::dev.off(),add=TRUE)
    draw()
    tree <- ms_content_current_grid()
    grDevices::dev.off()
    ms_content_record_native_grid(tree,data.frame(low=numeric(),high=numeric()),path,reference)
  }
  render(png_path);render(pdf_path,TRUE)
  invisible(TRUE)
}
ms_content_lattice_labels <- function(plot) {
  update(plot,main=NULL,sub=NULL,strip=function(...,factor.levels)
    lattice::strip.default(...,factor.levels=ms_content_text(factor.levels)))
}
