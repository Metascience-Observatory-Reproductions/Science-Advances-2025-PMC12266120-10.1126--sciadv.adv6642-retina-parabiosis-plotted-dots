# Reproducing data in "Heterochronic parabiosis uncovers AdipoR1 as a critical player in retinal rejuvenation" with a random number generator

**Summary**

- The y positions of **362 plotted dots** in the dot-and-bar charts of Fig. 2B to 2E and Fig. 5B (ERG a-wave, scotopic and photopic) equal R's `set.seed(123); runif()` scaled as `lo + (hi - lo) * u` with round `lo` and `hi`. Each group of 8 or 12 dots is one stretch of consecutive draws of one stream: 36 of the 50 groups read from the PDF match completely, 6 match for 5 to 7 dots (14 other dots differ), 8 do not match.
- The paper presents the dots as measurements of individual animals ("quantification bar charts", "Data are shown as the means ± SD") and does not say anything was simulated.
- Groups on the same stretch are exact linear transforms of one another (148 pairs, |r| ≥ 0.9999955), across Fig. 2 and Fig. 5. In 42 of 50 groups the error bar is the mean ± SD of the plotted dots and all 34 printed significance labels agree with ANOVA plus Bonferroni tests on them; in 3 groups the bar equals the mean ± SD of the generated values instead.

## Paper

Yidan Liu, Xiuxing Liu, Jianjie Lv, Qi Zhang, Zhenlan Yang, Xuhao Chen, Chenyang Gu, Chun Zhang, Yehong Zhuo, Wenru Su, "Heterochronic parabiosis uncovers AdipoR1 as a critical player in retinal rejuvenation", *Science Advances* 11(29), eadv6642 (2025). DOI: [10.1126/sciadv.adv6642](https://doi.org/10.1126/sciadv.adv6642); Europe PMC: [PMC12266120](https://europepmc.org/article/PMC/PMC12266120). An erratum (eaed4810, 21 November 2025) concerns the confocal images of Fig. 5C and 5D; the PDF used here carries the erratum notice.

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The paper has no data table or spreadsheet. The values are the dots of dot-and-bar charts, drawn as vector circles in the PDF: Fig. 2B (scotopic a-wave, 4 light intensities × 4 groups, 8 dots each), Fig. 2C to 2E (4 groups, 12 dots each), Fig. 2F (18 dots each), Fig. 5B (scotopic 4 intensities, photopic 2, × 3 groups, 8 dots each). `extract_points.py` reads each dot's y position and converts it to axis units with the axis ticks (`figure_points.csv`, 488 dots).

What the paper says. Fig. 2 caption: "quantification bar charts of a-wave (right) across different light densities in the indicated groups" (B) and "bar charts of quantification (far right, n = 6 per group)" (C to F). Fig. 5 caption: "( B ) Quantification bar charts of scotopic (left) and photopic (right) a-waves at different light densities across the indicated groups." Both: "Data are shown as the means ± SD. P values were analyzed using one-way ANOVA with Bonferroni post hoc test".

Methods (Experimental design): "Mice were randomly allocated to each group." and "In general, 3 to 12 biological replicates in each group were used in this study. The exact numbers of biological replicates in different experiments were stated in the figure legends." Data and materials availability: "All data needed to evaluate the conclusions in the paper are present in the paper and/or the Supplementary Materials." No sentence says any value was simulated or generated.

## Finding

R code that generates every claimed dot (Fig. 2F, where nothing matches, is left out; `replay.R` and `replay.py` run the same recipe and compare):

```r
set.seed(123)
u <- runif(60)                      # the one stream

# One entry per chart, groups in chart order (light intensity, then group); NA = no stretch matches.
# start = draws skipped, n = dots per group, lo and hi = bounds in axis units.
spec <- list(
  Fig2B = list(n = 8, int = rep(c(0.01,0.1,1,3), each = 4), grp = rep(c("Yiso","Yhet","Ahet","Aiso"), 4),
    start = c(2,10,2,10,NA,NA,2,10,2,10,18,26,2,10,18,26),
    lo = c(8,5.4,5.4,1.3,NA,NA,16.5,14,56,40,35,25,78,56,43,29),
    hi = c(25,19.4,14.5,8.2,NA,NA,37.0,21,135,116,84,55,145,136,98,60)),
  Fig2C = list(n = 12, grp = c("Yiso","Yhet","Ahet","Aiso"),
    start = c(2,2,2,2),
    lo = c(2.3,25,77,104),
    hi = c(16.0,77,230,280)),
  Fig2D = list(n = 12, grp = c("Yiso","Yhet","Ahet","Aiso"),
    start = c(2,14,NA,14),
    lo = c(2.2,15,NA,63),
    hi = c(20.0,40,NA,199)),
  Fig2E = list(n = 12, grp = c("Yiso","Yhet","Ahet","Aiso"),
    start = c(2,14,NA,2),
    lo = c(0.908,1.3,NA,3.4),
    hi = c(3.000,4.4,NA,7.4)),
  Fig5B_scotopic = list(n = 8, int = rep(c(0.01,0.1,1,3), each = 3), grp = rep(c("Young","Aged","AR"), 4),
    start = c(26,42,34,2,18,2,2,18,2,2,18,10),
    lo = c(10,2.5,4,24,15,19,51,23,30,70,33,48),
    hi = c(25,8.0,14,60,22,39,120,50,89,139,65,101)),
  Fig5B_photopic = list(n = 8, int = rep(c(3,10), each = 3), grp = rep(c("Young","Aged","AR"), 2),
    start = c(2,18,10,2,2,2),
    lo = c(4.3,3.2,4.0,5.3,4.2,4.8),
    hi = c(11.4,10.4,9.6,19.0,13.2,15.4))
)

dots <- do.call(rbind, lapply(names(spec), function(p) {
  s <- spec[[p]]
  do.call(rbind, lapply(which(!is.na(s$start)), function(i) {
    k <- seq_len(s$n)           # n consecutive draws, scaled to lo..hi
    data.frame(panel = p, intensity = if (is.null(s$int)) NA else s$int[i], group = s$grp[i], dot = k,
               value = s$lo[i] + (s$hi[i] - s$lo[i]) * u[s$start[i] + k])
  }))
}))
print(head(dots, 10))
cat(nrow(dots), "values for", length(unique(paste(dots$panel, dots$intensity, dots$group))), "groups\n")
```

- **Distribution.** Uniform: `lo + (hi - lo) * u`. `lo` and `hi` (axis units) are the roundest values that reproduce the dots: 26 groups have whole-number bounds, 15 one decimal, 1 (Fig. 2E Yiso, 0.908 to 3.000) three decimals.
- **Stream positions.** `start` is the number of draws skipped: 2, 10, 18, 26, 34, 42 (8 draws each, draws 3 to 50 in order) and 2 and 14 (12 draws each, Fig. 2C to 2E). Draws 1 and 2 are used by no dot.
- **Reuse.** One stretch serves several groups with different bounds (start 2: 14 groups of 8 dots and 7 of 12).
- **Partly matching groups.** The 6 groups with an off-stream dot are generated in full; only their matching dots are claimed (`not_reproduced.csv`).
- **The paper does not say the dots were generated.**
- **Tolerance.** A dot is reproduced when its drawn y position is within 0.01 pt of the generated one (largest difference 0.0071 pt, median 0.00074 pt). The PDF has no printed digits; its positions resolve about 0.001 pt.

Run `python replay.py`; it ends with:

```
362 of 362 claimed dots reproduced within 0.01 pt (R seed 123, 6 panels)
```

`Rscript replay.R` (base R) ends with `362 of 362 claimed dots reproduced in R within 0.01 pt`.

## Published vs generated values

"Published" is the dot position read from the PDF in axis units; * marks a dot that does not match (not claimed). Built from `compare.csv` and `not_reproduced.csv`; all 376 dots are in those files.

Fig. 5B, photopic a-wave, 10 cd·s/m² (stretch starting at 2; Young: bounds 5.3 to 19.0, Aged: 4.2 to 13.2, AR: 4.8 to 15.4):

<table>
<tr><th rowspan="2">dot</th><th colspan="2">Young</th><th colspan="2">Aged</th><th colspan="2">AR</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>10.903</td><td>10.903</td><td>7.881</td><td>7.881</td><td>9.135</td><td>9.135</td></tr>
<tr><td>2</td><td>13.397*</td><td>17.397</td><td>12.147</td><td>12.147</td><td>14.160</td><td>14.160</td></tr>
<tr><td>3</td><td>17.703*</td><td>18.184</td><td>12.664</td><td>12.664</td><td>14.769</td><td>14.769</td></tr>
<tr><td>4</td><td>5.924</td><td>5.924</td><td>7.610*</td><td>4.610</td><td>5.283</td><td>5.283</td></tr>
<tr><td>5</td><td>12.535</td><td>12.535</td><td>8.953</td><td>8.953</td><td>10.398</td><td>10.398</td></tr>
<tr><td>6</td><td>14.526*</td><td>17.526</td><td>12.232</td><td>12.232</td><td>14.260</td><td>14.260</td></tr>
<tr><td>7</td><td>12.855</td><td>12.855</td><td>9.163</td><td>9.163</td><td>10.645</td><td>10.645</td></tr>
<tr><td>8</td><td>11.556</td><td>11.556</td><td>8.310</td><td>8.310</td><td>9.640</td><td>9.640</td></tr>
</table>

Fig. 2C, RBC total sprouting length (µm), 12 dots per group (stretch starting at 2, bounds 2.3 to 16, 25 to 77, 77 to 230, 104 to 280; 1 axis unit = 0.19 pt, so 0.01 pt = 0.05 units):

<table>
<tr><th rowspan="2">dot</th><th colspan="2">Yiso</th><th colspan="2">Yhet</th><th colspan="2">Ahet</th><th colspan="2">Aiso</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>7.9</td><td>7.9</td><td>46.3</td><td>46.3</td><td>139.6</td><td>139.6</td><td>176.0</td><td>176.0</td></tr>
<tr><td>2</td><td>14.4</td><td>14.4</td><td>70.9</td><td>70.9</td><td>212.1</td><td>212.1</td><td>259.4</td><td>259.4</td></tr>
<tr><td>3</td><td>15.2</td><td>15.2</td><td>73.9</td><td>73.9</td><td>220.9</td><td>220.9</td><td>269.5</td><td>269.5</td></tr>
<tr><td>4</td><td>2.9</td><td>2.9</td><td>27.4</td><td>27.4</td><td>84.0</td><td>84.0</td><td>112.0</td><td>112.0</td></tr>
<tr><td>5</td><td>9.5</td><td>9.5</td><td>52.5</td><td>52.5</td><td>157.8</td><td>157.8</td><td>197.0</td><td>196.9</td></tr>
<tr><td>6</td><td>14.5</td><td>14.5</td><td>71.4</td><td>71.4</td><td>213.6</td><td>213.5</td><td>261.1</td><td>261.1</td></tr>
<tr><td>7</td><td>9.9</td><td>9.9</td><td>53.7</td><td>53.7</td><td>161.4</td><td>161.4</td><td>201.1</td><td>201.1</td></tr>
<tr><td>8</td><td>8.6</td><td>8.6</td><td>48.7</td><td>48.7</td><td>146.9</td><td>146.9</td><td>184.4</td><td>184.4</td></tr>
<tr><td>9</td><td>15.4</td><td>15.4</td><td>74.8</td><td>74.8</td><td>223.4</td><td>223.4</td><td>272.4</td><td>272.4</td></tr>
<tr><td>10</td><td>8.5</td><td>8.5</td><td>48.6</td><td>48.6</td><td>146.4</td><td>146.4</td><td>183.8</td><td>183.8</td></tr>
<tr><td>11</td><td>11.6</td><td>11.6</td><td>60.2</td><td>60.2</td><td>180.7</td><td>180.7</td><td>223.3</td><td>223.3</td></tr>
<tr><td>12</td><td>10.1</td><td>10.1</td><td>54.8</td><td>54.8</td><td>164.6</td><td>164.6</td><td>204.8</td><td>204.8</td></tr>
</table>

## Figure overlays

Red ring: a published dot that the generator reproduces. Black `+`: the generated value, at the dot's own x position and the page position of the generated y value. Grey ring: an extracted dot that is not reproduced (`python make_overlays.py`; the close-ups show that each `+` sits in the centre of its ring).

![Figure 2: 226 of 344 points reproduced](overlays/figure_2_overlay.png)

Figure 2 of Liu et al. 2025 (CC BY 4.0), with markers added.

![Figure 2B: 106 of 128 points reproduced](overlays/figure_2_zoom_B.png)

Figure 2 (panel B) of Liu et al. 2025 (CC BY 4.0), with markers added.

![Figure 5: 136 of 144 points reproduced](overlays/figure_5_overlay.png)

Figure 5 of Liu et al. 2025 (CC BY 4.0), with markers added.

![Figure 5B scotopic: 92 of 96 points reproduced](overlays/figure_5_zoom_scotopic.png)

Figure 5 (panel B, scotopic) of Liu et al. 2025 (CC BY 4.0), with markers added.

![Figure 5B photopic: 44 of 48 points reproduced](overlays/figure_5_zoom_photopic.png)

Figure 5 (panel B, photopic) of Liu et al. 2025 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Round bounds.** The 84 bounds fitted without rounding lie within 0.0037 pt of values with at most 1 decimal (one pair 3 decimals).
2. **No other start fits.** For the 36 fully matching groups the stretch leaves a largest residual of 0.0077 pt; the best of the other 2,990 starts leaves at least 0.243 pt.
3. **Other seeds** (`null_seeds.py`): with bounds round to one decimal, 41 of the 50 groups match seed 123; seeds 1, 2, 42, 124 and 321 match none, 2024 and 12345 one group each.
4. **Shared stretches.** The 42 groups use 8 stretches; groups on the same stretch (14 groups of 8 dots at start 2, for instance) have |r| ≥ 0.9999955 pairwise (148 pairs): different treatment groups and light intensities are exact linear transforms of one another.
5. **Error bars.** 42 of 50 equal the mean ± SD (n − 1) of the plotted dots within 0.01 pt. Of the 8 others, 4 are Fig. 2F; Fig. 2B 1 cd Yiso, Fig. 2B 3 cd Yhet and Fig. 5B scotopic 1 cd Young equal (within 0.001 pt) the mean ± SD of all 8 generated values, not of the plotted dots; Fig. 5B photopic 10 cd Young equals the generated values with only dots 2 and 6 replaced by the plotted ones.
6. **Dots off the stream.** 14 dots differ: 5 by a whole number of axis units (−10, −24, −4, −3, +3), the 6 in Fig. 2B by −2, −5, +1, +3, −3, −1 times 1.978 units, 3 by −5.381, −12.560 and −0.481.
7. **Printed statistics.** The captions state one-way ANOVA with Bonferroni post hoc tests. Recomputed from the plotted dots, all 34 brackets that could be read get the printed label (ns, *, **, ***, ****).
8. **Dots per group.** Fig. 2C to 2E plot 12 dots per group and Fig. 2F 18, against "n = 6 per group" in the captions; the ERG charts plot 8 and the captions give no n.

## Not explained

- **8 groups without a stretch:** Fig. 2B 0.1 cd Yiso and Yhet (best line holds 3 of 8 dots), Fig. 2D and 2E Ahet (3 of 12), and all four groups of Fig. 2F (4 of 18; the bars differ from the dots' mean ± SD, for example Yiso: 2.111 against 2.150).
- **14 dots of partly matching groups** (observation 6). The repository does not establish why they differ.
- **Draws 1 and 2** of the stream are used by no dot.
- **Other panels.** `scan_pdf.py` tested all 143 runs of at least 5 round dots on the 18 pages; no other run lies on the stream. The 89 runs of 5 dots (including Fig. 2G and 2H) have at most 4 dots on a line, which five points cannot distinguish from chance.

## Open checks

- What the authors' source data hold, and whether the 12 and 18 dots per group in Fig. 2C to 2F are eyes, sections or animals.
- No earlier version was found (a Europe PMC keyword search listed only the article). The supplement and the bars, traces and images were not examined.

## Technical notes

- R's `set.seed(123)` scrambles the seed into a Mersenne Twister state; `runif` returns the 32-bit word times 2^-32. `replay.py` implements this with NumPy and equals R's output exactly for the first 3,000 draws.
- The replay kit covers the screen's seven page-9 blocks: photopic 10 cd AR (F1B1), scotopic 1 cd AR (F1B2, F1B4), scotopic 3 cd AR (F1B3, F1B5), photopic 3 cd Aged (F1B6) and AR (F1B7). It counts a value as reproduced only to 1e-8, treating float32 PDF coordinates as printed digits, and so reports 0 of 47; dot positions resolve about 0.001 pt, so `replay.py` uses 0.01 pt.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access article-PDF screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam6' | — (R's generator) | R: `set.seed(123)`, then `106.74608964070438 + -28.595517459275644 * runif(10)` | 2–9 | 0 of 6 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam4' | — (R's generator) | R: `set.seed(123)`, then `109.17329120303785 + -21.86953430477453 * runif(10)` | 2–9 | 0 of 6 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam4' | — (R's generator) | R: `set.seed(123)`, then `102.5009406022997 + -19.644387917883062 * runif(18)` | 10–17 | 0 of 8 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam5' | — (R's generator) | R: `set.seed(123)`, then `109.1732903833338 + -21.86953337640778 * runif(10)` | 2–9 | 0 of 6 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam5' | — (R's generator) | R: `set.seed(123)`, then `102.50094474236462 + -19.644398208369243 * runif(18)` | 10–17 | 0 of 8 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam6' | — (R's generator) | R: `set.seed(123)`, then `111.06121252183313 + -19.42243885002335 * runif(26)` | 18–25 | 0 of 7 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12266120.1/PMC12266120.1.pdf [page 9], y 'p9-fam6' | — (R's generator) | R: `set.seed(123)`, then `108.90260756490522 + -15.10649060407971 * runif(18)` | 10–17 | 0 of 6 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `figure_*.csv`, `recipe.csv` | dots, error bars, axes, brackets read from the PDF; per-group stretch start, n, lo, hi |
| `replay.py`, `replay.R`, `checks.py` | regenerate and compare (NumPy; base R); supporting observations |
| `compare.csv`, `not_reproduced.csv` | written by `replay.py`: published, generated, diff per dot |
| `extract_points.py`, `scan_pdf.py` | read the PDF (need PyMuPDF and the PDF in `sources/`) |
| `fit_groups.py`, `null_seeds.py`, `screen/` | how the recipe was found; saved outputs |
| `make_overlays.py`, `overlays/` | draws rings and `+` markers on the published figures (needs PyMuPDF, matplotlib, the PDF in `sources/`; run `replay.py` first); the PNGs shown above |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgments). "Funding: This work was supported by the following: National Natural Science Foundation of China (824B2040 to Y.L.); National Key Research and Development Project of China (2020YFA0112701 to Y.Z.); Science and Technology Program of Guangzhou, China (202206080005 to Y.Z.); and China National Postdoctoral Program for Innovative Talents (BX20240440 to X.L.)."
