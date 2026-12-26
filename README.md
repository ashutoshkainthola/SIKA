# SIKA 7

Stress-Integrated Kinematic Analysis for rock slopes. The single-file Python program includes an interactive worked example and the Batseri normal-faulting scenario study.

## Run in a browser

**[Start SIKA in GitHub Codespaces](https://codespaces.new/ashutoshkainthola/SIKA)** · [Resume a codespace](https://github.com/codespaces)

1. Sign in to GitHub. Create a codespace on the main branch, or resume the existing SIKA codespace.
2. Allow the initial environment setup to finish. The app starts automatically. If the browser tab does not open, go to **Ports** and open **SIKA** on port **8501**. Keep the port private.
3. Choose a Batseri cut or edit the starting example. Select **Run analysis**. Use **Full Python report** for the report, six plots and CSV data including Monte Carlo and sensitivity outputs.

The live workspace runs the original Python calculations. Codespaces usage counts toward your GitHub allowance. Stop the codespace when finished. If the server did not start, check the terminal with `cat /tmp/sika-browser.log`, then run `python app.py` if necessary.

## Work offline

Open [SIKA.html](SIKA.html), select **Download raw file** on GitHub and open the saved HTML file in a browser with JavaScript enabled. No Python installation or network connection is needed. Keep this file private because it includes all eight Batseri examples.

Offline mode implements deterministic screening in JavaScript. It supports custom sets, the stress tensor, planar and flexural geometry, wedge plane diagnostics, a stereonet, K versus M, CSV export and saving or loading inputs. It excludes Monte Carlo, the full orientation sweep and optional mechanical toppling. Use the Python workspace for the full report. Both browser modes assume regional disturbance zero, a friction cap of 70°, a 20° planar tolerance and a 30° flexural tolerance. The shared-reference plots in the full report use the first set's JRC. The set tables use each set's own JRC.

## Local Python setup

Use Python 3.12 and open a terminal in the directory containing `sika7.py`.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python sika7.py
```

For the same browser interface locally, run `python app.py` and open [localhost:8501](http://127.0.0.1:8501). The private development server binds to the loopback interface only.

On Windows PowerShell, use `.venv\Scripts\Activate.ps1` for the activation step.

At the first prompt, type `y` to run the example with the defaults. To enter your own observations, follow the prompts and press Enter to retain a displayed value. Angles are in degrees. Input dip direction is clockwise from north. Without an interactive console the program uses its embedded inputs.

The default example writes a report, CSV tables and PNG figures to `sika_output/`. Keep a separate copy of outputs you want to retain before repeating a run.

## Batseri analysis

```bash
python sika7.py --batseri
```

This runs the eight embedded Batseri cuts and writes five CSV tables and one plot to `batseri_scenarios/`. Check the validity flag alongside each mobilisation result. The input inventory is part of the source file. Keep the repository private unless those data are cleared for release.

## Reading the results

| Symbol | Meaning |
| --- | --- |
| k | Mean horizontal stress divided by vertical stress |
| K | Graded planar geometry score between 0 and 1 |
| M | Ambient shear stress divided by estimated shear resistance on one plane |
| M_A, M_B | Separate mobilisation values for the two planes bounding a candidate wedge |

The assumed stress scenarios are for screening. K does not measure failure probability. M does not establish block or wedge equilibrium. Flexural toppling is screened separately. The optional mechanical toppling models require additional inputs.

## Verification

The program runs its built-in checks on startup. To run those checks alone, use the following command.

```bash
python test_sika.py
```

The supplied Python source corresponds to the SIKA 8 manuscript. The repository excludes manuscripts, separate field workbooks and generated results.
