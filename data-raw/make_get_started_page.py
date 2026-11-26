# Builds website/get-started.qmd from vignettes/gpgrm.Rmd (same text, static code blocks), so the
# vignette stays the single source. Run from the repo root: python3 data-raw/make_get_started_page.py
import re

src = open("vignettes/gpgrm.Rmd").read()
body = src.split("---", 2)[2]
# drop the knitr setup chunk
body = re.sub(r"```\{r, include = FALSE\}.*?```\n", "", body, flags=re.S)
# figure chunk -> markdown image with alt text
body = re.sub(
    r'```\{r, eval = TRUE, echo = FALSE, out.width = "100%", fig.alt = "(.*?)"\}\nknitr::include_graphics\("trajectories.png"\)\n```',
    r'![Posterior trajectories of six respondents from the example panel.](assets/get_started_trajectories.png){fig-alt="\1"}',
    body,
)
body = body.replace("```{r, eval = FALSE}", "```r")
# self-link to the website is redundant on the website itself
body = re.sub(r" The same walkthrough is on the\n\[website\]\(.*?\)\.", "", body)
body = body.replace("(`vignette(\"gpgrm\")`)", "")
# explicit anchors used from other pages
body = body.replace("## 5. Item parameters", "## 5. Item parameters {#item-parameters}")
body = body.replace("## 8. Next steps", "## 8. Next steps {#next-steps}")

header = '''---
title: "Get started with the R package gpgrm"
subtitle: "Fit the GP-GRM to ordinal panel data in R, step by step"
description: "Tutorial: install the R package gpgrm, prepare long-format panel data, fit the Gaussian Process Graded Response Model with stanli, check convergence, and get item thresholds, latent scores and continuous-time trajectories."
---
<!-- Generated from vignettes/gpgrm.Rmd by data-raw/make_get_started_page.py; edit the vignette. -->
'''
open("website/get-started.qmd", "w").write(header + body)
