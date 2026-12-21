# Joint-Life Annuity Valuation under Alternative Copula Structures

Repository: https://github.com/chongchongcho/joint-life-annuity-copula

This repository contains the complete data, R implementation, numerical results, figures, LaTeX sources, and bilingual reports for a 50-year joint-life annuity issued to two lives aged 45. Sex-specific Lee-Carter models are fitted to Australian Human Mortality Database rates for 1921-2021. Clayton, Frank, Gumbel, and Gaussian survival copulas are evaluated at Kendall's tau = 0.2, 0.4, 0.6, and 0.8, with independence as the valuation benchmark.

## Repository contents

```text
main.R                         One-command analytical workflow
install_packages.R            R dependency installer
R/                            Annotated model, valuation, plotting, and checking modules
data/raw/                     Original HMD input
data/processed/               Cleaned fitting panel
output/tables/                Complete numerical results
output/figures/               15 vector PDF and 15 high-resolution PNG figures
output/logs/                  Data, analytical, and numerical run records
tests/                        Independent calculation script
docs/                         Detailed R guide and verification notes
paper_en/                     Editable English LaTeX paper
paper_zh/                     Editable Chinese LaTeX translation
reports/                      Compiled English and Chinese PDF reports
```

## Run the analysis

R 4.3 or a later compatible version is recommended.

```bash
Rscript install_packages.R
Rscript main.R
Rscript tests/independent_verification.R
```

The workflow reads `data/raw/Mx_1x1 Australia.txt` and writes processed data, model objects, tables, figures, and logs. Package versions and the actual run environment are recorded in `output/logs/run_log.txt`. Detailed conventions and output definitions are documented in `docs/R_Project_Guide.md`.

## Compile the papers

The English paper uses pdfLaTeX and BibTeX:

```bash
cd paper_en
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

The Chinese translation uses XeLaTeX and requires Noto CJK fonts. Nimbus Roman and Nimbus Sans font files are supplied under `paper_zh/fonts/` with their license notice.

```bash
cd paper_zh
xelatex main.tex
bibtex main
xelatex main.tex
xelatex main.tex
```

The English report is 12 A4 pages with 1.5 line spacing. The Chinese report is a complete translation with matching equations, tables, figures, and references.

## Main numerical outputs

The independent actuarial present value is 21.527020 per unit of annual benefit at a 3% discount rate.

| Kendall's tau | Clayton | Frank | Gumbel | Gaussian |
|---:|---:|---:|---:|---:|
| 0.2 | 21.970306 | 21.795648 | 21.772157 | 21.817060 |
| 0.4 | 22.407573 | 22.085775 | 22.062447 | 22.150422 |
| 0.6 | 22.735173 | 22.387092 | 22.397344 | 22.506090 |
| 0.8 | 22.901288 | 22.682517 | 22.747990 | 22.826870 |

`output/tables/tab_decomp_yearly.csv` contains independent and copula annual discounted payment values, excess survival probabilities, discounted increments, and cumulative increments. `output/tables/tab_stage_contrib.csv` contains independent value, copula value, and increment allocations for five attained-age bands.

## Data source

Human Mortality Database. Australia, Death Rates (Period 1x1), 1921-2021. Max Planck Institute for Demographic Research, University of California, Berkeley, and French Institute for Demographic Studies. Available at https://www.mortality.org/.

The source file is retained unchanged in `data/raw/`. Total rates are excluded from model fitting; the estimation panel uses female and male rates at ages 0-100.

## Authors

Xuanchong Guo, Zhengkun Liu, Qianming Yue, Zhe Cao, Qiang Ma, Shaoze Chen, Yi Zhang, and Hao Wu.
