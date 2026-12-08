# Cancer Registry Statistics Labs

Two interactive, no-code teaching tools built around simulated colorectal cancer registries. All data are simulated for teaching and describe no real patients.

## 1. Registry Methods Lab (advanced)

For medical students who know the basics: which methods to choose, what to adjust for, and the biases registry studies are known for. The true effects are built into the simulation, so every method can be checked against the truth.

- English: https://alp-digital-health.github.io/registry-stats-lab/methods.html
- Azərbaycanca: https://alp-digital-health.github.io/registry-stats-lab/methods-az.html

Stations: question → method · missing data · confounding and what to adjust for · immortal time bias · competing risks · lead-time bias · multiple testing.

Files: `methods.html`, `methods-az.html`, `registry_methods_simulated.csv` (2,000 patients), `registry_methods_demo.R` (needs only R and the survival package).

Built-in truths: surgery HR 0.70 for cancer death; rural residence HR 1.15 at the same stage; Drug X has no effect.

## 2. Basic statistics lab

Introductory statistics: variable types, mean vs median, confidence intervals, p-values, Kaplan–Meier curves.

- English: https://alp-digital-health.github.io/registry-stats-lab/
- Azərbaycanca: https://alp-digital-health.github.io/registry-stats-lab/az.html

Files: `index.html`, `az.html`, `cancer_registry_simulated.csv` (1,000 patients), `registry_demo.R`.
