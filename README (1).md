# LoopLens

**An interactive tool for understanding how control systems and measuring instruments respond to changes.**

LoopLens is a website made with Python and Streamlit. It lets students and anyone interested in engineering try different system settings, view the response on a graph and understand what the results mean.

You can open it here:

**Website:** https://looplens-analyzer.streamlit.app/  
**GitHub:** https://github.com/anjanamadhu1902/Looplens

## What can you do with LoopLens?

LoopLens brings a few useful engineering experiments together in one place.

### Control system response

Choose a plant model, change its settings and see how the system responds to a step input. The app shows the response as a graph and calculates values such as:

- Overshoot: how far the response rises above its final value.
- Rise time: how long it takes to rise from 10% to 90% of its final change.
- Settling time: how long it takes to stay close to its final value.
- Steady-state error: the difference between the target and the final output.

### PID tuning

Try changing the proportional, integral and derivative gains. You can see how each setting affects the response. The Tuning Lab also provides common tuning methods and an automatic tuning option.

### Robustness testing

Check how the controller behaves when the plant characteristics change. This helps show whether a controller can still perform well when the system is not exactly as expected.

### Sensor response

Explore how different sensors respond to a step or ramp input. The app includes example sensor models and options for creating a custom first-order or second-order sensor.

### Static calibration

Upload calibration readings and examine properties such as sensitivity, zero offset, linearity, hysteresis, repeatability and dead zone.

### RC and RLC lab validation

Enter circuit component values to generate a theoretical RC or RLC response. You can also upload oscilloscope data and compare it with the theoretical response.

### Analyse your own data

Upload a CSV file containing recorded system data. Select the columns that represent time and output, and the app will analyse the response.

## How does it work?

You change settings using controls on the page. Streamlit sends the updated values to the Python code, which runs the calculation again. The graphs and results then update on the website.

For the main control-system section, LoopLens supports three plant models:

**Second-order system**

```text
             K × wn²
G(s) = -------------------------
       s² + 2ζwns + wn²
```

**First-order plus dead time (FOPDT)**

```text
             K × e^(-θs)
G(s) = -------------------------
              τs + 1
```

**Third-order system**

```text
                 K
G(s) = -------------------------
             (τs + 1)³
```

Here, K is the plant gain, wn is natural frequency, ζ is damping ratio, τ is the time constant and θ is dead time.

The RC and RLC page uses circuit values such as resistance, capacitance and inductance to build its own circuit model. This is separate from the general plant models above.

## Tools used

- **Python** – performs the calculations.
- **Streamlit** – creates the website and its interactive controls.
- **NumPy** – handles numerical calculations.
- **SciPy** – helps build and simulate system models.
- **pandas** – reads and works with CSV files.
- **Plotly** – displays interactive graphs.

## Run LoopLens on your computer

You need Python and Git installed.

1. Open a terminal.
2. Download the project:

```bash
git clone https://github.com/anjanamadhu1902/Looplens.git
cd Looplens
```

3. Create a virtual environment:

```bash
python -m venv .venv
```

4. Activate it.

On Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

On macOS or Linux:

```bash
source .venv/bin/activate
```

5. Install the required libraries:

```bash
pip install -r requirements.txt
```

6. Start the website locally:

```bash
streamlit run main.py
```

Open the local address shown in the terminal. It is usually `http://localhost:8501`.

## Project files

```text
Looplens/
│
├── main.py
├── requirements.txt
├── .streamlit/
│   └── config.toml
│
├── README.md
├── HANDOFF.md
└── PARAMETERS.md
```

`main.py` contains the application. `requirements.txt` lists the Python libraries it needs. The `.streamlit` folder contains the Streamlit settings.

## Screenshots

Screenshots can be added here later. For example, place an image in a folder named `screenshots` and add:

```markdown
![LoopLens home page](screenshots/home.png)
```

## Things to remember

LoopLens is a learning and analysis tool. Its control-system results come from mathematical models; it does not control or measure a physical system directly. The RC/RLC page can analyse uploaded oscilloscope data, but the accuracy of the comparison depends on the quality of the measurement.

The generic plant models do not ask for R, L and C values. Use the separate RC/RLC Lab Validation page when you want to work with those circuit components.

## Ideas for future development

- Add more circuit and plant models.
- Make it easier to identify CSV columns automatically.
- Allow users to download graphs and experiment reports.
- Add more sample datasets for laboratory exercises.
- Add automated tests for the calculations.

## Contributing

If you want to improve LoopLens, create a separate branch, make and test your changes, then submit a pull request. Please update the documentation when you add or change a feature.
