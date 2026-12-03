# COS and AC-COS replication

## Requirements

MATLAB R2025a or later (tested in R2026a). No extra toolboxes, internet
connection, or installation is required. Keep these files together.

## How to run

Set MATLAB's Current Folder to this folder, open one of the scripts below,
and press **Run** for the whole file. Each script runs independently; there
is no required order.

| Script | Experiment |
| --- | --- |
| [replicate_simulations.m](replicate_simulations.m) | Accuracy tables, convergence and strike-dependence figures, leading and two-term corrections, interval checks, and Gamma filtering. |
| [replicate_alphabet.m](replicate_alphabet.m) | Calibration and numerical comparisons for the 36 included option quotes, with market-fit figures, integer term counts, price bounds, and timings. |
| [replicate_timing.m](replicate_timing.m) | Separate-output timings at seven strikes, including setup and tail costs. |

[CosMethods.m](CosMethods.m) contains the symmetric-VG COS and AC-COS pricing
methods. [alphabet_quotes.csv](alphabet_quotes.csv) contains the observed
quotes used by the empirical script.

## Outputs

Tables are printed and remain in the workspace; figures open on screen.
Nothing is saved. Set `showFigures = false` near the top of a script to run
without figures. Allow several minutes for the full simulation experiment.
Timings depend on the computer. Simulation searches have a 30-second budget;
`NaN` in a count table means the target was not reached in the tested search.

## Data source

Yang and Hospedales (2023), *Mixture of Normalizing Flows for European Option
Pricing*. Alphabet calls observed on 3 February 2020, with 11 days to maturity.
Source: [qmfin/option_data](https://github.com/qmfin/option_data).

## Licence

The MATLAB code and documentation are available under the [MIT License](LICENSE).
The third-party data in `alphabet_quotes.csv` are excluded from this licence.
The source repository does not state a data redistribution licence; including
the quotes here does not establish permission to redistribute them.
