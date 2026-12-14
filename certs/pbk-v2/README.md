# Exponent profiles for p + b^k, version 2

Use Bash, Git, Python 3.12 or later, Rust >= 1.88 with Cargo, shasum and /usr/bin/time.
Install NumPy in the interpreter that runs the replay. Use a venv and activate it
before running the script because `python -I` ignores user site-packages.
From this directory run `bash rs/replay.sh /absolute/path/to/romanoff-c45-v1.4.0`.
The first run fetches locked dependencies and rebuilds scalar atoms.
The two upper columns in main.tex are checked on every run.
The paired ceilings for 3, 5, 6, 7 and 10 are respectively
0.33318800, 0.37249070, 0.26222067, 0.28460728 and 0.25680440.

## Inputs

Use romanoff-c45 v1.4.0 at 4fc216bb5f85ec62a382ce26aa85c7b166eedfad.
The scalar remainder relies on previously verified histogram bins.
To regenerate them and the unchanged lower certificates, unset UPPER_BASES
and run `bash certs/pbk/verify.sh --full` from that checkout.
The binary cells are trusted, unchecked here, for a control only.
LaVerdi's project 29 figures are comparisons only. See the paper's Inputs
for the source pins and analytic assumptions.
