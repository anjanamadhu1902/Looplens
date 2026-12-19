# LoopLens – Developer Handoff

This guide is for someone who wants to understand the project, run it on their computer or continue developing it.

## 1. What is LoopLens?

LoopLens is a Python and Streamlit application for exploring control systems and measurement experiments.

It includes:

- Step-response simulation and performance calculations.
- PID controller tuning.
- Robustness testing.
- First-order and second-order sensor response.
- Static calibration analysis.
- RC and RLC circuit response comparison.
- Analysis of data uploaded as a CSV file.
- A theory section for learning the main ideas.

The live version is at https://looplens-analyzer.streamlit.app/.

The source code is stored at https://github.com/anjanamadhu1902/Looplens/.

## 2. Project files

```text
Looplens/
│
├── main.py
│   Main application. It contains the calculations,
│   page layouts, graphs and user controls.
│
├── requirements.txt
│   Lists the Python libraries needed to run the app.
│
├── .streamlit/
│   └── config.toml
│       Streamlit appearance and configuration.
│
├── README.md
│   General information about the project.
│
├── HANDOFF.md
│   This guide for the next developer.
│
└── PARAMETERS.md
    Explanation of the settings used in the app.
```

Most of the application is currently in `main.py`. There are not separate Python files for each page.

## 3. What each part of the application does

The app is divided into pages. The page navigation and the functions that build each page are in `main.py`.

### Control system pages

**Overview** is the main simulation page. It reads the selected plant, PID gains and experiment settings, runs the simulation, then displays the response graph and performance values.

**Tuning Lab** helps compare PID settings. It includes common tuning rules, an automatic tuning option and a map showing how different proportional and integral gains affect a selected performance measure.

**Robustness** repeats the simulation with slightly changed plant parameters. It gives an idea of how sensitive the controller is to changes in the system.

### Measurement pages

**Sensor Dynamics** models the response of example sensors and custom first-order or second-order sensors.

**Static Characteristics** reads calibration values and calculates characteristics such as sensitivity, linearity and hysteresis.

**Lab Validation** builds an RC or RLC circuit model from the component values. It can compare the theoretical response with data exported from an oscilloscope.

### Data and learning pages

**Your Data** accepts a CSV file containing recorded system values. The user selects the relevant columns before the app calculates response measurements.

**Theory** explains common response terms and includes a small interactive second-order system example.

## 4. How the main simulation works

The main control-system simulation follows this general process:

1. The user selects a plant model and enters its values.
2. The app creates the plant transfer function.
3. SciPy converts the model into a form that can be simulated at the selected time step.
4. The PID controller calculates the control signal from the difference between the setpoint and measured output.
5. The plant output is updated at each simulation step.
6. Noise, load disturbance and actuator limits are included when selected.
7. The app calculates response measurements and draws the graphs.

The three main plant models are:

```text
Second order:
             K × wn²
G(s) = -------------------------
       s² + 2ζwns + wn²

FOPDT:
             K × e^(-θs)
G(s) = -------------------------
              τs + 1

Third order:
                 K
G(s) = -------------------------
             (τs + 1)³
```

The RC/RLC page has a separate circuit model. Do not confuse the general plant gain and time-constant settings with the physical R, L and C values used on that page.

## 5. Important functions in the source code

The names below are useful when looking through `main.py`.

| Function | What it does |
|---|---|
| `build_plant()` | Creates the selected plant model. |
| `simulate()` | Runs the closed-loop simulation. |
| `smooth()` | Smooths a signal when smoothing is enabled. |
| `step_metrics()` | Calculates step-response measurements. |
| `margins()` | Estimates gain and phase margins. |
| `score()` | Checks results against the selected performance targets. |
| `diagnose()` | Gives suggestions based on the measured response. |
| `fit_fopdt()` | Fits a first-order plus dead-time model to response data. |
| `classic_rules()` | Calculates PID settings using common tuning rules. |
| `autotune()` | Searches for PID settings using an optimisation method. |
| `tuning_map()` | Calculates results over a range of proportional and integral gains. |
| `fit_second_order()` | Fits a second-order model to response data. |

The page-building functions start with `page_`. They create the visible controls, text, results and charts for their respective pages.

## 6. Libraries used

The libraries are listed in `requirements.txt`.

- **Streamlit:** page layout, controls and interaction.
- **NumPy:** arrays and numerical operations.
- **SciPy:** transfer functions, simulation and optimisation.
- **pandas:** reading and processing uploaded CSV files.
- **Plotly:** interactive graphs.

If you use a new external Python library, add it to `requirements.txt` so that the hosted app can install it too.

## 7. Run the project locally

First clone the repository:

```bash
git clone https://github.com/anjanamadhu1902/Looplens.git
cd Looplens
```

Create a virtual environment:

```bash
python -m venv .venv
```

Activate it on Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Or on macOS/Linux:

```bash
source .venv/bin/activate
```

Install the libraries and run the app:

```bash
pip install -r requirements.txt
streamlit run main.py
```

Streamlit will show a local web address in the terminal. Open that address in your browser.

## 8. Making changes

A few things to check before changing the project:

- If you add a new plant model, update the plant selection and `build_plant()` so the model is actually created and simulated.
- If you add a new user setting, give it a clear label and unit. Explain it in `PARAMETERS.md`.
- If you change the response calculations, check `step_metrics()` and test the result with simple step responses.
- If you add a new page, add it to the page navigation and make sure the page router calls the correct function.
- If you change the libraries, update `requirements.txt`.
- Keep the README and this handoff guide in step with the actual application.

Try the change locally before pushing it to GitHub.

## 9. Testing checklist

After making changes, check the following:

- The app starts without an error.
- Every page opens.
- Each of the three plant models can be selected and simulated.
- Changing PID gains changes the response as expected.
- Noise, disturbance and actuator limits work.
- The Tuning Lab returns tuning results.
- Robustness testing completes.
- Sensor presets and custom sensor settings work.
- Static Characteristics works with the sample data and a valid CSV.
- Lab Validation works for both RC and RLC.
- Your Data can read a suitable CSV file.
- The deployed app starts successfully after the GitHub update.

## 10. Known limitations

- The main control-loop simulation is mathematical. It does not connect to a real controller or physical plant.
- The general plant selector does not take resistance, capacitance and inductance as inputs. Those component values are used on the separate RC/RLC Lab Validation page.
- Uploaded data must have suitable numeric columns. The user must select the correct columns.
- A poor-quality or very short recording may produce unreliable response measurements.
- The model fitted to uploaded data is an approximation and may not describe every real system.
- Robustness testing checks a set of simulated variations. It is not proof that a real system is safe or stable.
- The repository did not include an automated test suite or a licence file when it was inspected.

## 11. Git and deployment

The website is hosted using Streamlit Community Cloud and linked to the GitHub repository.

A typical update workflow is:

```bash
git pull
# Make and test your changes
git status
git add .
git commit -m "Explain what you changed"
git push
```

After pushing, check the Streamlit Cloud deployment page and logs if the website does not update or shows an error.

Do not add passwords, access tokens, private data or your virtual environment folder to GitHub.

## 12. Before handing the project to someone else

Make sure the next developer has:

- Access to the GitHub repository.
- The live website link.
- Python and Git installed.
- The instructions in this file and in `README.md`.
- The parameter explanations in `PARAMETERS.md`.

The best starting point is to run the existing project without making changes. Once it works locally, the next developer can make one change at a time and test it.
