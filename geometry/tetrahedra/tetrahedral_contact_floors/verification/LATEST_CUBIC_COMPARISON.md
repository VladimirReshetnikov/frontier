# Comparison with the late cubic-amplification attachment

**PASS: the frozen result remains strictly stronger.** The late report proves

    Gamma_old=20689/10000,
    theta_old=13565334/8265625,
    U_old=(2008546875/4521778)^(1/3)
         =7.62999485387436853549267174988304655085...

The frozen two-depth result gives

    Gamma_new=2069/1000,
    theta_new=8139434/4959375,
    U_new=(3615384375/8139434)^(1/3)
         =7.62992186010726229694532263608637016538...

Exact rational comparisons establish

    Gamma_new-Gamma_old = 1/10000,
    theta_new-theta_old = 1168/24796875,
    U_old^3-U_new^3 = 117299137500/9201178398413 > 0.

The endpoint decreases by

    0.00007299376710623854734911379667638548...

The interval width above the common lower endpoint 9/2 decreases by

    0.00233207307085139268096079189488866929... percent.

Both roots were enclosed independently between strict rational bounds spaced
by 10^(-70), using integer cube-root bisection and exact cubing. The improvement
and percentage were then bounded by rational interval arithmetic. The displayed
decimals are explanatory; the exact inequalities are in the JSON receipt.

## Finite dependency

The entire `finite/` directory of the late report is byte-identical to the
frozen package's `finite/` directory: **146 files in each directory, including
all 125 primary case logs, with no extra, missing, or changed file**. The common
native-source SHA-256 is

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

The common completed-run manifest SHA-256 is

    cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017

Thus this attachment introduces no stronger finite premise than the one
already audited and used by the frozen result. No native finite traversal was
rerun for this comparison.

The machine-readable receipt is `research/latest_cubic_comparison.json`.
The independent standard-library script is
`research/depth_latest/code/compare_latest_cubic.py`. Neither comparison file
changes the main output package.
