#!/usr/bin/env Rscript
###
#  The MIT License
#
#  Copyright (C) 2021-2025 Giulio Genovese
#
#  Author: Giulio Genovese <giulio.genovese@gmail.com>
#
#  Permission is hereby granted, free of charge, to any person obtaining a copy
#  of this software and associated documentation files (the "Software"), to deal
#  in the Software without restriction, including without limitation the rights
#  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
#  copies of the Software, and to permit persons to whom the Software is
#  furnished to do so, subject to the following conditions:
#
#  The above copyright notice and this permission notice shall be included in
#  all copies or substantial portions of the Software.
#
#  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
#  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
#  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
#  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
#  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
#  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
#  THE SOFTWARE.
###

options(error = function() {traceback(3); q("no", 1)})

assoc_plot_version <- '2025-08-19-postgwas-validated'
suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
if (capabilities()[['cairo']]) options(bitmapType = 'cairo')

parser <- OptionParser('usage: assoc_plot.R [options] --genome <GRCh37|GRCh38> --vcf|--tbx <file>')
parser <- add_option(parser, c('--genome'), type = 'character', help = 'genome assembly (e.g. GRCh38)', metavar = '<assembly>')
parser <- add_option(parser, c('--nauto'), type = 'integer', help = 'number of autosomes', metavar = '<integer>')
parser <- add_option(parser, c('--vcf'), type = 'character', help = 'input VCF file', metavar = '<file.vcf>')
parser <- add_option(parser, c('--as'), action = 'store_true', default = FALSE, help = 'input VCF file has allelic shift information')
parser <- add_option(parser, c('--csq'), action = 'store_true', default = FALSE, help = 'whether coding variant should be flagged as red')
parser <- add_option(parser, c('--tbx'), type = 'character', help = 'input REGENIE/PLINK summary statistics', metavar = '<file.gz>')
parser <- add_option(parser, c('--region'), type = 'character', help = 'region to plot', metavar = '<region>')
parser <- add_option(parser, c('--min-af'), type = 'double', help = 'minimum minor allele frequency [0]', metavar = '<float>')
parser <- add_option(parser, c('--min-lp'), type = 'double', help = 'minimum -log10 p-val [2]', metavar = '<integer>')
parser <- add_option(parser, c('--loglog-pval'), type = 'double', help = '-log10 p-val threshold for using log-log scale in visualization plot', metavar = '<integer>')
parser <- add_option(parser, c('--max-height'), type = 'double', help = 'raw negative-log10-P ceiling (before display transformation)', metavar = '<float>')
parser <- add_option(parser, c('--spacing'), type = 'integer', help = 'spacing between chromosomes [10]', metavar = '<integer>')
parser <- add_option(parser, c('--pdf'), type = 'character', help = 'output PDF file', metavar = '<file.pdf>')
parser <- add_option(parser, c('--png'), type = 'character', help = 'output PNG file', metavar = '<file.png>')
parser <- add_option(parser, c('--svg'), type = 'character', help = 'output SVG file', metavar = '<file.svg>')
parser <- add_option(parser, c('--width'), type = 'double', help = 'inches width of the output file [7.0]', metavar = '<float>')
parser <- add_option(parser, c('--height'), type = 'double', help = 'inches height of the output file [3.5/7.0]', metavar = '<float>')
parser <- add_option(parser, c('--fontsize'), type = 'integer', help = 'font size [12]', metavar = '<integer>')

parser <- add_option(parser, c('--bcftools'), type = 'character')
parser <- add_option(parser, c('--plot-data-csv'), type = 'character')
parser <- add_option(parser, c('--manhattan-counts'), type = 'character')
parser <- add_option(parser, c('--plot-type'), type = 'character')
parser <- add_option(parser, c('--qq-points'), type = 'character')
parser <- add_option(parser, c('--qq-height'), type = 'double')
parser <- add_option(parser, c('--qq-render-max-points'), type = 'integer')
parser <- add_option(parser, c('--qq-point-color'), type = 'character')
parser <- add_option(parser, c('--qq-reference-color'), type = 'character')
parser <- add_option(parser, c('--qq-point-size'), type = 'double')
parser <- add_option(parser, c('--qq-reference-line-width'), type = 'double')
parser <- add_option(parser, c('--qq-pdf'), type = 'character')
parser <- add_option(parser, c('--qq-png'), type = 'character')
parser <- add_option(parser, c('--qq-svg'), type = 'character')
parser <- add_option(parser, c('--threads'), type = 'integer')
parser <- add_option(parser, c('--significance'), type = 'double')
parser <- add_option(parser, c('--suggestive'), type = 'double')
parser <- add_option(parser, c('--single-height'), type = 'double')
parser <- add_option(parser, c('--genome-height'), type = 'double')
parser <- add_option(parser, c('--dpi'), type = 'integer')
parser <- add_option(parser, c('--lp-field'), type = 'character')
parser <- add_option(parser, c('--af-field'), type = 'character')
parser <- add_option(parser, c('--as-field'), type = 'character')
parser <- add_option(parser, c('--consequence-field'), type = 'character')
parser <- add_option(parser, c('--consequence-info-field'), type = 'character')
parser <- add_option(parser, c('--coding-terms'), type = 'character')
parser <- add_option(parser, c('--highlight-min-lp'), type = 'double')
parser <- add_option(parser, c('--exact-highlight-terms'), action = 'store_true', default = FALSE)
parser <- add_option(parser, c('--chromosome-label-policy'), type = 'character')
parser <- add_option(parser, c('--chromosome-prefix'), type = 'character')
parser <- add_option(parser, c('--axis-label-rows'), type = 'integer')
parser <- add_option(parser, c('--axis-label-angle'), type = 'double')
parser <- add_option(parser, c('--axis-label-fontsize'), type = 'double')
parser <- add_option(parser, c('--y-axis-tick-fontsize'), type = 'double')
parser <- add_option(parser, c('--y-axis-title-fontsize'), type = 'double')
parser <- add_option(parser, c('--axis-tick-length-pt'), type = 'double')
parser <- add_option(parser, c('--manhattan-axis-line-width'), type = 'double')
parser <- add_option(parser, c('--manhattan-point-size'), type = 'double')
parser <- add_option(parser, c('--manhattan-point-stroke'), type = 'double')
parser <- add_option(parser, c('--manhattan-coding-point-size'), type = 'double')
parser <- add_option(parser, c('--extreme-lp-threshold'), type = 'double')
parser <- add_option(parser, c('--extreme-lp-break'), type = 'double')
parser <- add_option(parser, c('--extreme-lp-gap-fraction'), type = 'double')
parser <- add_option(parser, c('--extreme-upper-scale-ratio'), type = 'double')
parser <- add_option(parser, c('--caption-fontsize'), type = 'double')
parser <- add_option(parser, c('--caption-template'), type = 'character')
parser <- add_option(parser, c('--input-records'), type = 'integer')
parser <- add_option(parser, c('--check-runtime'), action = 'store_true', default = FALSE)

args <- parse_args(parser, commandArgs(trailingOnly = TRUE), convert_hyphens_to_underscores = TRUE)
runtime_packages <- c('optparse', 'data.table', 'ggplot2')
runtime_versions <- vapply(runtime_packages, function(x) as.character(packageVersion(x)), character(1))
runtime_version <- paste(c(R.version.string, paste(runtime_packages, runtime_versions)), collapse = '; ')
if (args$check_runtime) {
  cat(runtime_version, '\n')
  quit(status = 0)
}
write(runtime_version, stderr())

# The Python boundary supplies schema-validated canonical values.
required_options <- c('nauto', 'min_af', 'min_lp', 'loglog_pval', 'spacing', 'width', 'fontsize', 'bcftools', 'plot_type', 'threads', 'significance', 'suggestive', 'single_height', 'genome_height', 'dpi', 'lp_field', 'af_field', 'as_field', 'consequence_field', 'coding_terms')
if (args$csq) required_options <- c(required_options, 'consequence_info_field', 'highlight_min_lp')
if (!is.null(args$plot_type) && args$plot_type != 'qq') {
  required_options <- c(required_options, 'manhattan_axis_line_width', 'manhattan_point_size',
                        'manhattan_point_stroke', 'manhattan_coding_point_size')
}
missing_options <- required_options[vapply(required_options, function(x) is.null(args[[x]]), logical(1))]
if (is.null(args$chromosome_label_policy) || is.null(args$chromosome_prefix)) stop('Missing resolved chromosome label policy or prefix')
if (any(vapply(c('axis_label_rows', 'axis_label_angle', 'axis_label_fontsize', 'y_axis_tick_fontsize', 'y_axis_title_fontsize', 'axis_tick_length_pt', 'extreme_lp_gap_fraction', 'extreme_upper_scale_ratio', 'caption_fontsize', 'caption_template', 'input_records'), function(x) is.null(args[[x]]), logical(1)))) stop('Missing resolved axis or caption settings')
if (length(missing_options)) stop(paste('Missing resolved adapter options:', paste(missing_options, collapse = ', ')))
if (args$loglog_pval <= 1) stop('loglog-pval must exceed one for a monotone log-log scale')
setDTthreads(args$threads)

write(paste('assoc_plot.R', assoc_plot_version, 'http://github.com/freeseek/score'), stderr())

if (is.null(args$genome) || !args$genome %in% c('GRCh37', 'GRCh38')) {print_help(parser); stop('--genome accepts only GRCh37 or GRCh38')}
if (is.null(args$vcf) && is.null(args$tbx)) {print_help(parser); stop('either --vcf or --tbx is required')}
if (!is.null(args$vcf) && !is.null(args$tbx)) {print_help(parser); stop('cannot use --vcf and --tbx at the same time')}
if (is.null(args$vcf) && args$as) {print_help(parser); stop('--as requires --vcf')}
if (args$as && args$min_af > 0) {print_help(parser); stop('--as cannot be used with --min-af')}
if (is.null(args$vcf) && is.null(args$as_vcf) && args$csq)  {print_help(parser); stop('--csq requires --vcf')}
if (!args$plot_type %in% c('manhattan', 'qq', 'both')) stop('Invalid resolved plot type')
formats <- c('pdf', 'png', 'svg')
manhattan_paths <- setNames(lapply(formats, function(format) args[[format]]), formats)
qq_paths <- setNames(lapply(formats, function(format) args[[paste0('qq_', format)]]), formats)

render_plot <- function(plot, paths, height) {
  if (all(vapply(paths, is.null, logical(1)))) stop('An image destination is required')
  if (!is.null(paths$png) && !capabilities('png')) stop('PNG export requires R with PNG support')
  if (!is.null(paths$svg) && !capabilities('cairo')) stop('SVG export requires R with Cairo support')
  devices <- list(
    pdf = function(path) pdf(path, width = args$width, height = height),
    png = function(path) png(path, width = args$width, height = height, units = 'in', res = args$dpi),
    svg = function(path) svg(path, width = args$width, height = height)
  )
  for (format in names(devices)) {
    if (!is.null(paths[[format]])) {
      devices[[format]](paths[[format]])
      tryCatch(print(plot), finally = invisible(dev.off()))
    }
  }
}

read_plot_query <- function(cmd, names, header = FALSE) {
  write(paste('Command:', cmd), stderr())
  query_file <- tempfile()
  on.exit(unlink(query_file))
  query_status <- system(paste(cmd, '>', shQuote(query_file)))
  if (query_status != 0) stop(paste('Association query failed with exit status', query_status))
  if (file.size(query_file) == 0) stop('Nothing to be plotted after the configured filters')
  setNames(fread(file = query_file, sep = '\t', header = header, na.strings = '.',
                 colClasses = list(character = 1L), data.table = FALSE), names)
}

render_qq <- function() {
  if (is.null(args$vcf) || is.null(args$qq_points) ||
      is.null(args$qq_render_max_points) || is.null(args$qq_height)) {
    stop('Missing resolved QQ input, plotting, or output settings')
  }
  # The Manhattan query can use bcftools display filters. QQ needs the full LP field.
  fmt <- paste0('%ALT[\\t%', args$lp_field, '{0}]\\n')
  cmd <- paste(shQuote(args$bcftools), 'query --format', shQuote(fmt), shQuote(args$vcf))
  data <- read_plot_query(cmd, c('alt', 'lp'))
  if (any(is.na(data$alt) | grepl(',', data$alt, fixed = TRUE))) stop('QQ plot requires biallelic associations')
  stored_lp <- data$lp
  values <- suppressWarnings(as.numeric(stored_lp))
  if (any(is.nan(values) | (!is.na(stored_lp) & (!is.finite(values) | values < 0)))) {
    stop('QQ association LP values must be finite and nonnegative')
  }
  missing <- sum(is.na(values))
  observed <- sort(values[!is.na(values)], decreasing = TRUE)
  n <- length(observed)
  if (n == 0L) stop('No valid association LP values remain for the QQ plot')
  rm(data, stored_lp, values)
  ranks <- seq_len(n)
  points <- data.table(rank = ranks, expected_lp = -log10(ranks / (n + 1)), observed_lp = observed)
  fwrite(points, args$qq_points, compress = 'gzip')
  # Thin only the figure, using log-spaced ranks to resolve the extreme tail.
  # Preserve the highest ranks and the full audit regardless of display budget.
  display <- points
  if (n > args$qq_render_max_points) {
    index <- unique(round(exp(seq(0, log(n), length.out = args$qq_render_max_points))))
    display <- points[index]
  }
  write(sprintf('QQ: input records: %d; missing LP: %d; ranked: %d; rendered: %d',
                n + missing, missing, n, nrow(display)), stderr())
  plot <- ggplot(display, aes(x = expected_lp, y = observed_lp)) +
    annotate('segment', x = 0, y = 0, xend = points$expected_lp[1], yend = points$expected_lp[1],
                 colour = args$qq_reference_color, linetype = 'dashed',
                 linewidth = args$qq_reference_line_width) +
    geom_point(colour = args$qq_point_color, size = args$qq_point_size) +
    labs(x = 'Expected -log10(p-value)', y = 'Observed -log10(p-value)') +
    theme_classic(base_size = args$fontsize) +
    theme(
      axis.title = element_text(size = args$y_axis_title_fontsize),
      axis.text.x = element_text(size = args$axis_label_fontsize),
      axis.text.y = element_text(size = args$y_axis_tick_fontsize),
      axis.line = element_line(linewidth = args$qq_reference_line_width),
      axis.ticks = element_line(linewidth = args$qq_reference_line_width),
      axis.ticks.length = grid::unit(args$axis_tick_length_pt, 'pt')
    )
  render_plot(plot, qq_paths, if (is.null(args$height)) args$qq_height else args$height)
}

if (args$plot_type != 'manhattan') render_qq()
if (args$plot_type == 'qq') quit(status = 0)
if (is.null(args$plot_data_csv) || is.null(args$manhattan_counts)) stop('Missing Manhattan audit destinations')

if (args$genome == 'GRCh37') {
  # Assembly invariants: https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes
  chrlen <- setNames(c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431, 135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520, 48129895, 51304566, 155270560), c(1:22,'X'))
} else if ( args$genome == 'GRCh38' ) {
  chrlen <- setNames(c(248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468, 156040895), c(1:22,'X'))
}


# ---------------------------------
# Inflate widths of small chromosomes , it will increase the chromosome width 
# ---------------------------------

if ( !is.null(args$vcf) ) {
  fmt <- '%CHROM\\t%POS\\t%ALT'
  names <- c('chrom', 'pos', 'alt')
  if (args$as) {
    fmt <- paste0(fmt, '\\t%', args$as_field, '{0}\\t%', args$as_field, '{1}')
    names <- c(names, 'as0', 'as1')
  } else {
    fmt <- paste0(fmt, '[\\t%', args$lp_field, '{0}]')
    names <- c(names, 'lp')
  }
  if (!args$as && (args$min_af>0 || args$min_lp>0)) {
    opt_filter <- ' --include \''
    if (args$min_af>0) opt_filter <- paste0(opt_filter, 'FORMAT/', args$af_field, '>', args$min_af, ' & FORMAT/', args$af_field, '<1-', args$min_af)
    if (args$min_af>0 && args$min_lp>0) opt_filter <- paste0(opt_filter, ' & ')
    if (args$min_lp>0) opt_filter <- paste0(opt_filter, 'FORMAT/', args$lp_field, '>=', args$min_lp)
    opt_filter <- paste0(opt_filter, '\'')
  } else opt_filter <- ''
  if (!is.null(args$region)) opt_regions <- paste0(' --regions ', shQuote(args$region)) else opt_regions <- ''
  if (args$csq) {
    fmt <- paste0(fmt, '\\t%', args$consequence_field)
    names <- c(names, 'consequence')
    # --keep-sites preserves records without annotations; only colouring changes.
    cmd <- paste0(shQuote(args$bcftools), ' +split-vep --annotation ', shQuote(args$consequence_info_field), ' --keep-sites --format ', shQuote(paste0(fmt, '\\n')), opt_filter, opt_regions, ' ', shQuote(args$vcf))
  } else {
    cmd <- paste0(shQuote(args$bcftools), ' query --format ', shQuote(paste0(fmt, '\\n')), opt_filter, opt_regions, ' ', shQuote(args$vcf))
  }
} else {
  if ( !is.null(args$region) ) {
    cmd <- past0e('tabix --print-header "', args$tbx, '" ', strsplit(args$region,','))
  } else {
    cmd <- paste0('zcat "', args$tbx, '"')
  }
  if (!is.null(args$min_af)) {
    filter <- paste0('$af>', args$min_af, ' && $af<', 1-args$min_af, ' && $lp!="NA" && $lp>=', args$min_lp)
  } else {
    filter <- paste0('$lp!="NA" && $lp>=', args$min_lp)
  }
  cmd <- paste(cmd, '| awk \'NR==1 {for (i=1; i<=NF; i++) f[$i] = i; if ("CHROM" in f) chrom=f["CHROM"]; else chrom=f["#CHROM"]; if ("GENPOS" in f) pos=f["GENPOS"]; else pos=f["POS"]; if ("A1FREQ" in f) af=f["A1FREQ"]; else af=f["A1_FREQ"]; if ("NEG_LOG10_P" in f) lp=f["NEG_LOG10_P"]; else if ("LOG10P" in f) lp=f["LOG10P"]; else lp=f["LOG10_P"]} NR==1 || NR>1 &&', filter , '{print $chrom"\\t"$pos"\\t"$lp}\'')
  names <- c('chrom', 'pos', 'lp')
}

df <- read_plot_query(cmd, names, header = is.null(args$vcf))

input_rows <- nrow(df)
zero_total <- 0L
if (!is.null(args$vcf) && any(grepl(',', df$alt, fixed = TRUE))) stop('Manhattan plots require biallelic associations; split multiallelic records before plotting')
if (args$as) {
  counts <- c(df$as0, df$as1)
  if (any(!is.finite(counts) | counts < 0 | counts != floor(counts))) stop('Allelic-shift counts must be finite nonnegative integers')
  positive_totals <- (df$as0 + df$as1) > 0
  zero_total <- sum(!positive_totals)
  write(paste('Zero-total allelic-shift records:', zero_total), stderr())
  df <- df[positive_totals, ]
  # A symmetric exact two-sided binomial probability cannot exceed one.
  df$lp = -pmin(0, log(2) + pbinom(pmin(df$as0, df$as1), df$as0 + df$as1, .5, log.p = TRUE)) / log(10)
  df <- df[df$lp >= args$min_lp & !is.na(df$lp),]
} else {
  df <- df[!is.na(df$lp),]
}

if (nrow(df) == 0) {
  stop('Nothing to be plotted after the configured filters')
}

lp_excluded <- input_rows - zero_total - nrow(df)
write(paste('Query rows:', input_rows, '; retained:', nrow(df), '; missing/filtered LP:', input_rows - nrow(df)), stderr())
if (any(!is.finite(df$lp) | df$lp < 0)) stop('Association LP values must be finite and nonnegative')
df$source_chrom <- as.character(df$chrom)
df$chrom <- df$source_chrom
if (args$chromosome_label_policy == 'strip_prefix') {
  selected <- startsWith(df$chrom, args$chromosome_prefix)
  df$chrom[selected] <- substring(df$chrom[selected], nchar(args$chromosome_prefix) + 1)
} else if (args$chromosome_label_policy != 'exact') stop('Unsupported chromosome label policy')
write(paste('Chromosome label policy:', args$chromosome_label_policy, '; labels changed:', sum(df$chrom != df$source_chrom)), stderr())
unknown <- setdiff(unique(df$chrom), names(chrlen))
if (length(unknown)) stop(paste('Chromosome labels absent from the selected assembly:', paste(unknown, collapse = ', ')))
if (any(!is.finite(df$pos) | df$pos < 1 | df$pos != floor(df$pos) | df$pos > chrlen[df$chrom])) stop('Positions must be valid one-based coordinates in the selected assembly')
# The supported human assemblies share the same primary chromosome set.
if (args$nauto > length(chrlen) - 1L) stop('--nauto exceeds the assembly autosome count')
chrlen <- chrlen[c(seq_len(args$nauto), length(chrlen))]
selected <- df$chrom %in% names(chrlen)
outside_chromosomes <- sum(!selected)
write(paste('Records outside selected chromosomes:', outside_chromosomes), stderr())
df <- df[selected, ]
above_ceiling <- 0L
if (!is.null(args$max_height)) {
  selected <- df$lp <= args$max_height
  above_ceiling <- sum(!selected)
  write(paste('Points above configured plot ceiling:', above_ceiling), stderr())
  df <- df[selected, ]
}
if (nrow(df) == 0) stop('Nothing to be plotted within the selected chromosomes and plot ceiling')
df$chrom <- factor(df$chrom, levels = names(chrlen))
# Index offsets by chromosome name, never by subset factor codes.
offsets <- setNames(c(0, head(cumsum(args$spacing * 1e6 + chrlen), -1)), names(chrlen))
df$chrompos <- unname(offsets[as.character(df$chrom)]) + df$pos
df$raw_lp <- df$lp

if (is.null(args$height)) {
  if (length(unique(df$chrom)) == 1) {
    args$height <- args$single_height
  } else {
    args$height <- args$genome_height
  }
}

if (!is.null(args$max_height)) {
  max_height <- args$max_height
} else {
  max_height <- max(df$lp, -log10(args$significance), -log10(args$suggestive))
}

# Locate an empty LP interval before rescaling. Reference lines are protected
# alongside the plotted associations, and an explicit breakpoint stays fixed.
observed_max_lp <- max(df$raw_lp)
display_break <- args$extreme_lp_break
upper_start <- display_break
if (is.null(display_break) && !is.null(args$extreme_lp_threshold) &&
    observed_max_lp >= args$extreme_lp_threshold) {
  values <- sort(unique(c(df$raw_lp, -log10(args$significance), -log10(args$suggestive))))
  left <- head(values, -1)
  right <- tail(values, -1)
  widths <- right - left
  candidates <- which(left >= args$min_lp & right >= args$extreme_lp_threshold &
                      right <= observed_max_lp &
                      widths >= args$extreme_lp_gap_fraction * (observed_max_lp - min(df$raw_lp)))
  if (length(candidates)) {
    chosen <- candidates[which.max(widths[candidates])]
    # Round inwards, leaving padding between the split and any points.
    step <- 10^floor(log10(widths[chosen] / 10))
    display_break <- (floor(left[chosen] / step) + 1) * step
    upper_start <- (ceiling(right[chosen] / step) - 1) * step
  }
}
compress_extreme <- !is.null(display_break) && !is.null(args$extreme_lp_threshold) &&
                    observed_max_lp >= args$extreme_lp_threshold
y_label <- '-log10(p-value)'
if (compress_extreme) {
  omitted_range <- upper_start > display_break
  upper_plot_start <- if (omitted_range) display_break + display_break * args$extreme_upper_scale_ratio / 10 else display_break
  upper_slope <- min(1, (display_break * args$extreme_upper_scale_ratio) /
                       (observed_max_lp - upper_start))
  transform_lp <- function(x) {
    upper <- if (omitted_range) x >= upper_start else x > upper_start
    x[upper] <- upper_plot_start + (x[upper] - upper_start) * upper_slope
    x
  }
  lower_ticks <- pretty(c(0, display_break))
  upper_ticks <- pretty(c(upper_start, observed_max_lp))
  tick_lab <- sort(unique(c(lower_ticks[lower_ticks < display_break], display_break, upper_start,
                            upper_ticks[upper_ticks > upper_start & upper_ticks <= observed_max_lp])))
  tick_pos <- transform_lp(tick_lab)
  if (omitted_range) {
    write(sprintf('Extreme LP display: skipped empty LP interval (%g, %g); largest retained LP: %g',
                  display_break, upper_start, observed_max_lp), stderr())
  } else {
    write(sprintf('Extreme LP display: compressed above %g; largest retained LP: %g; upper slope: %.8g',
                  display_break, observed_max_lp, upper_slope), stderr())
  }
} else {
  # Existing log-log display used for ordinary ranges.
  transform_lp <- function(x) {
    selected <- x > args$loglog_pval
    x[selected] <- args$loglog_pval * log10(x[selected]) / log10(args$loglog_pval)
    x
  }
  tick_pos <- unique(round(seq(1, transform_lp(max_height), length.out = 10)))
  tick_lab <- round(ifelse(tick_pos < args$loglog_pval, tick_pos,
                           args$loglog_pval^(tick_pos / args$loglog_pval)))
}
max_loglog <- transform_lp(max_height)
df$lp <- transform_lp(df$lp)
significance_y <- transform_lp(-log10(args$significance))
suggestive_y <- transform_lp(-log10(args$suggestive))
write(paste('Reference lines (raw P / plotted Y):', args$significance, significance_y, ';', args$suggestive, suggestive_y), stderr())

if (length(unique(df$chrom)) == 1) {
  p <- ggplot(df, aes(x = pos/1e6, y = lp)) +
    geom_hline(yintercept = significance_y, color = 'red', lty = 'longdash',linewidth = 0.3) +
    geom_hline(yintercept = suggestive_y, color = 'gray30', lty = 'longdash',linewidth = 0.4) +
    geom_point(size = args$manhattan_point_size, stroke = args$manhattan_point_stroke) +
    scale_x_continuous(paste('Chromosome', unique(df$chrom), '(Mbp position)'), expand = c(.01,.01)) +
    scale_y_continuous(y_label, breaks = tick_pos, labels = tick_lab, expand = c(.01,.01)) +
    theme_bw(base_size = args$fontsize)
  
} else {
  chromosome_span <- range(as.integer(df$chrom))
  axis_chromosomes <- names(chrlen)[seq.int(chromosome_span[1], chromosome_span[2])]
  axis_centres <- (offsets[axis_chromosomes] + chrlen[axis_chromosomes] / 2) / 1e6
  axis_limits <- c(offsets[chromosome_span[1]],
                   offsets[chromosome_span[2]] + chrlen[chromosome_span[2]]) / 1e6
  write(sprintf('Chromosome axis: %s; label rows: %d',
                paste(axis_chromosomes, collapse = ', '), args$axis_label_rows), stderr())
  write(sprintf('Chromosome label angle: %g degrees; size: %g pt',
                args$axis_label_angle, args$axis_label_fontsize), stderr())
  p <- ggplot(df, aes(x = chrompos/1e6, y = lp, color = as.numeric(chrom)%%2 == 1)) +
    geom_hline(yintercept = significance_y, color = 'red', lty = 'longdash',linewidth = 0.3) +
    geom_hline(yintercept = suggestive_y, color = 'gray30', lty = 'longdash',linewidth = 0.4) +
    geom_point(size = args$manhattan_point_size, stroke = args$manhattan_point_stroke) +
    scale_x_continuous(NULL, breaks = axis_centres, labels = axis_chromosomes,
                       limits = axis_limits, expand = c(.01, .01),
                       guide = guide_axis(angle = args$axis_label_angle,
                                          n.dodge = args$axis_label_rows,
                                          check.overlap = args$axis_label_rows == 1)) +
    scale_y_continuous(y_label, breaks = tick_pos, labels = tick_lab, expand = c(.01,.01)) +
    scale_color_manual(guide = 'none', values = c('FALSE' = 'dodgerblue', 'TRUE' = 'gray')) +
    theme_bw(base_size = args$fontsize)
}

p <- p + theme(
  axis.text.x = element_text(size = args$axis_label_fontsize),
  axis.text.y = element_text(size = args$y_axis_tick_fontsize),
  axis.title.y = element_text(size = args$y_axis_title_fontsize),
  axis.ticks.length = grid::unit(args$axis_tick_length_pt, 'pt'),
  panel.border = element_blank(),
  axis.line = element_line(colour = 'black', linewidth = args$manhattan_axis_line_width),
  axis.ticks = element_line(linewidth = args$manhattan_axis_line_width)
)
if (compress_extreme && display_break > args$min_lp) {
  # Compact, spine-centred break marks follow Christophersen et al., Fig. 2.
  anchor <- grid::unit(0.5, 'npc')
  mark <- grid::unit(args$y_axis_tick_fontsize / 4, 'pt')
  axis_x <- anchor + grid::unit(0.5, 'pt')
  bottom <- grid::unit(0, 'npc')
  top <- grid::unit(1, 'npc')
  # With a data gap the ends follow its two limits. A fixed break uses physical padding.
  gap <- if (omitted_range) grid::unit(0, 'pt') else 1.4 * mark
  # Match the grid line widths produced by ggplot2 for the intact axes.
  axis_pen <- grid::gpar(col = 'black', lwd = args$manhattan_axis_line_width * ggplot2::.pt)
  lower_axis <- grid::segmentsGrob(x0 = axis_x, x1 = axis_x, y0 = bottom, y1 = top - gap,
                                   gp = axis_pen)
  upper_axis <- grid::segmentsGrob(x0 = axis_x, x1 = axis_x, y0 = bottom + gap, y1 = top,
                                   gp = axis_pen)
  slash_at <- function(y) {
    grid::grobTree(grid::segmentsGrob(
      x0 = axis_x, x1 = axis_x + 2 * mark, y0 = y, y1 = y + mark,
      gp = axis_pen, vp = grid::viewport(clip = 'off')
    ))
  }
  p <- p + theme(axis.line.y = element_blank()) +
    annotation_custom(lower_axis, xmin = -Inf, xmax = -Inf, ymin = -Inf, ymax = display_break) +
    annotation_custom(upper_axis, xmin = -Inf, xmax = -Inf, ymin = upper_plot_start, ymax = Inf) +
    annotation_custom(slash_at(anchor - gap), xmin = -Inf, xmax = -Inf,
                      ymin = display_break, ymax = display_break) +
    annotation_custom(slash_at(anchor + gap), xmin = -Inf, xmax = -Inf,
                      ymin = upper_plot_start, ymax = upper_plot_start)
  if (omitted_range) {
    write(sprintf('Y-axis spine gap from LP %g to %g', display_break, upper_start), stderr())
  } else {
    write(sprintf('Y-axis spine gap centred at LP %g', display_break), stderr())
  }
}
caption <- args$caption_template
if (nzchar(caption)) {
  caption_values <- list(plotted_records = nrow(df), input_records = args$input_records, minimum_lp = args$min_lp, minimum_af = args$min_af, loglog_threshold = args$loglog_pval, lp_scale = y_label, empty_chromosomes = paste(setdiff(names(chrlen), unique(as.character(df$chrom))), collapse = ', '))
  for (key in names(caption_values)) caption <- gsub(paste0('{', key, '}'), as.character(caption_values[[key]]), caption, fixed = TRUE)
  write(paste('Plot caption:', caption), stderr())
  p <- p + labs(caption = caption) +
    theme(plot.caption = element_text(size = args$caption_fontsize, hjust = 0))
}

# this errors out when df is empty
if (args$csq) {
  highlight_terms <- strsplit(args$coding_terms, ',', fixed = TRUE)[[1]]
  if (args$exact_highlight_terms) {
    annotations <- unique(df$consequence)
    tokens <- strsplit(tolower(annotations), '[,&[:space:]]+')
    requested <- tolower(highlight_terms)
    matches <- vapply(tokens, function(values) any(sub('^\\*+', '', values) %in% requested),
                      logical(1))
    df$coding <- matches[match(df$consequence, annotations)]
  } else {
    df$coding <- FALSE
    for (annotation in highlight_terms) {
      df$coding <- df$coding | grepl(annotation, df$consequence, fixed = TRUE)
    }
  }
  consequence_matches <- sum(df$coding)
  df$coding <- df$coding & df$raw_lp >= args$highlight_min_lp
  write(sprintf('Highlight cutoff (original LP): %.16g; consequence matches: %d',
                args$highlight_min_lp, consequence_matches), stderr())
  write(sprintf('Highlighted consequence records: %d of %d', sum(df$coding), nrow(df)), stderr())
  p <- p + geom_point(data = df[df$coding, ], size = args$manhattan_coding_point_size,
                      stroke = args$manhattan_point_stroke, color = 'red')
}

xlim <- FALSE
if ( !is.null(args$region) ) {
  if (grepl(':', args$region) && grepl('-', args$region)) {
    left <- as.numeric(gsub('^.*:', '', gsub('-.*$', '', args$region)))
    right <- as.numeric(gsub('^.*-', '', args$region))
    xlim <- TRUE
  }
}

if (!is.null(args$max_height) && xlim) {
  p <- p + coord_cartesian(xlim = c(left, right)/1e6, ylim = c(transform_lp(args$min_lp), max_loglog))
} else if (xlim) {
  p <- p + coord_cartesian(xlim = c(left, right)/1e6)
} else if (!is.null(args$max_height)) {
  p <- p + coord_cartesian(ylim = c(transform_lp(args$min_lp), max_loglog))
}

render_plot(p, manhattan_paths, args$height)
fwrite(data.table(query_excluded = args$input_records - input_rows, zero_total = zero_total,
                  lp_excluded = lp_excluded, outside_chromosomes = outside_chromosomes,
                  above_ceiling = above_ceiling), args$manhattan_counts)
# Preserve the exact plotted values and untransformed LP in the point audit.
fwrite(df, args$plot_data_csv, sep = ',', na = 'NA', compress = 'gzip')
