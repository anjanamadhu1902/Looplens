# LoopLens – Understanding the Parameters

This guide explains the settings in LoopLens in everyday language. You do not need to know all the equations before using the app. Start with the short explanations, then look at the equations when you want to understand what is happening behind the graph.

**A useful tip:** Change one setting at a time. This makes it much easier to see what that setting actually does.

## 1. Plant settings

A plant is the system being controlled. It could represent a motor, a temperature process or another system. LoopLens uses mathematical models to represent its behaviour.

### Model

Choose the type of mathematical model.

- **Second-order:** useful for systems that can show oscillation and overshoot.
- **FOPDT:** a first-order system with an additional delay.
- **Third-order:** represents a system with three first-order factors.

The model choice decides which of the other plant settings are used.

### Gain (K)

Gain tells you how much the plant output changes for a given input, after the system has settled.

- Default: `1.0`
- Available values: `0.1` to `10.0`
- Unit: no unit in the normalised model

If you increase K, the plant produces a larger output for the same input. In a feedback loop, this also changes the overall loop gain, so the overshoot and stability can change.

### Natural frequency (wn)

This setting is used by the second-order model. It gives an idea of how quickly the system can respond.

- Default: `2.0 rad/s`
- Available values: `0.2` to `10.0 rad/s`

A higher natural frequency usually makes the response faster. It does not by itself decide how much the system overshoots; damping also matters.

### Damping ratio (zeta)

Damping tells you how much the system resists oscillation.

- Default: `0.4`
- Available values: `0.05` to `2.0`
- Unit: none

This is one of the easiest settings to understand by looking at the graph:

- A small damping ratio usually gives a more oscillatory response and more overshoot.
- Increasing damping reduces the oscillations.
- At a damping ratio of 1, the ideal second-order system is critically damped.
- Above 1, the ideal response is overdamped and does not oscillate.

### Time constant (tau)

The time constant is used by the FOPDT and third-order models. It describes how quickly each first-order part of the system responds.

- Default: `2.0 s`
- Available values: `0.1` to `10.0 s`

A larger time constant means a slower response. A smaller time constant means a faster response.

### Dead time (theta)

Dead time is the delay between applying an input and seeing its effect at the output.

- Default: `0.0 s`
- Available values: `0.0` to `5.0 s`

Increasing dead time shifts the response later. It can also make feedback control more difficult because the controller has to act before it can see the result of its previous action.

### Plant equations

The second-order model is:

```text
              K × wn²
G(s) = ---------------------------
       s² + 2 × zeta × wn × s + wn²
```

The FOPDT model is:

```text
             K × e^(-theta × s)
G(s) = ---------------------------
                 tau × s + 1
```

The third-order model is:

```text
                 K
G(s) = ---------------------------
             (tau × s + 1)³
```

Here, `s` is the Laplace variable. The app represents the FOPDT delay as a delay in the simulation.

## 2. PID controller settings

A PID controller tries to make the output follow the target. It looks at the error, which is the difference between the target and the measured output.

### Proportional gain (Kp)

The proportional part reacts to the error that exists right now.

- Default: `2.0`
- Available values: `0` to `50`

Increasing Kp usually makes the controller react more strongly. This can make the response faster, but too much Kp can cause overshoot, oscillation or actuator saturation.

### Integral gain (Ki)

The integral part keeps adding up the error over time. It helps remove an error that remains after the response has settled.

- Default: `1.0`
- Available values: `0` to `50`

Increasing Ki can reduce steady-state error. If it is too high, the response may overshoot more or take longer to settle.

### Derivative gain (Kd)

The derivative part reacts to how quickly the measured output is changing. It can help the controller slow down before the output overshoots.

- Default: `0.2`
- Available values: `0` to `20`

Increasing Kd can reduce overshoot, but derivative action can also react to measurement noise. LoopLens uses a filtered derivative to reduce this problem.

The controller uses all three parts together:

```text
Controller output = proportional part
                  + integral part
                  + derivative part
```

The exact result depends on all three gains and on the plant being controlled. There is no single set of gains that is best for every plant.

## 3. Experiment settings

These settings decide how the simulation is carried out.

### Duration

How long the simulation runs.

- Default: `20 s`
- Available values: `5` to `100 s`

Increase the duration if the system is slow and you need to see whether it eventually settles.

### Time step (dt)

How often the simulation updates the system.

- Default: `0.01 s`
- Available values: `0.005`, `0.01`, `0.02` and `0.05 s`

A smaller time step gives more points on the graph and a finer simulation. It also means more calculations. A larger time step runs with fewer points and may miss some detail in a fast response.

### Step size

The size of the change in the target value.

- Default: `1.0`
- Available values: `0.1` to `100.0`

For example, if the step size is 2, the target changes by 2 units at the selected step time.

### Step time

The time at which the target changes.

- Default: `1.0 s`
- Available values: `0` to `5 s`

Changing this setting moves the step input earlier or later in the experiment.

### Sensor noise

Real measurements are not always perfectly clean. This setting adds random noise to the measured output.

- Default: `0`
- Available values: `0` to `0.2`

Increasing the value makes the measurement noisier. You may see a rougher graph, and the controller may react to the noise.

### Load disturbance

A disturbance is an unwanted change that affects the system.

- Default: `0`
- Available values: `-2` to `2`

A positive or negative value adds a disturbance at the plant input. This lets you see how well the controller brings the output back towards the target.

### Disturbance time

The time at which the disturbance is introduced.

- Default: set from the experiment duration when a non-zero disturbance is used
- Available values: `2 s` to the total experiment duration

This control is relevant when the disturbance is not zero.

### Actuator limits

The actuator is the part that applies the controller's command to the plant. It cannot always produce any value the controller asks for.

- Default lower limit: `-10`
- Default upper limit: `10`
- Limits are selected within `-50` to `50`

If the controller asks for a value outside these limits, the command is clipped. This is called saturation. Tight limits can make the system slower and can increase tracking error.

### Smoothing window

This setting controls how much the displayed signal is smoothed.

- Default: `1`
- Available values: `1` to `51`, in steps of 2

A value of 1 means no smoothing is applied. A larger valid window makes the signal look smoother, but too much smoothing can hide peaks or change the measured overshoot.

### Settling band

The settling band decides how close the output must be to its final value before it counts as settled.

- Choices: `±2%` or `±5%`

The ±2% band is stricter. The output must get closer to the final value, so its settling time is usually longer than when the ±5% band is used.

## 4. Performance targets

These values are targets used to judge the response. They do not directly change the plant.

| Target | Default | Available values | Meaning |
|---|---:|---:|---|
| Maximum overshoot | 10% | 1% to 100% | The response should not rise more than this percentage above its final change. |
| Maximum settling time | 10 s | 0.1 s to 100 s | The response should settle within this time. |
| Maximum rise time | 2 s | 0.05 s to 50 s | The response should rise from 10% to 90% within this time. |
| Maximum steady-state error | 1% | 0.1% to 50% | The final output should be close to the target. |

## 5. Tuning Lab settings

### Tuning map metric

This selects what the Kp and Ki map displays.

- Overshoot
- Settling time
- ITAE (integral of time multiplied by absolute error)

The map is calculated using a range of Kp and Ki values around the current settings. It is not a separate physical plant setting.

### Auto-tuning and tuning rules

The Tuning Lab can calculate possible PID gains using:

- Ziegler–Nichols
- Cohen–Coon
- IMC/Lambda
- Automatic optimisation

These methods suggest controller gains. They do not guarantee that the settings will be best for every real system. Always check the response graph and performance values.

## 6. Robustness settings

Robustness testing checks how the controller performs when the plant values are changed.

### Plant parameter variation

- Default: `25%`
- Available values: `0%` to `60%`

A larger percentage means the test uses a wider range of changed plant values.

### Number of random plants

- Default: `30`
- Available values: `10` to `60`

This is the number of changed plant cases tested. More cases give a larger sample but take longer to run.

The result is a simulation study, not proof that a physical system will always be stable.

## 7. Sensor Dynamics settings

The Sensor Dynamics page lets you select an example sensor or create a custom sensor.

### Available examples

| Sensor | Model | Starting value used by the preset |
|---|---|---|
| Exposed-junction thermocouple | First order | Time constant = 3 s |
| RTD in a thermowell | First order | Time constant = 9 s |
| Strain-gauge pressure transducer | Second order | Natural frequency = 250 Hz, damping = 0.6 |
| Moving-coil meter pointer | Second order | Natural frequency = 0.6 Hz, damping = 0.5 |
| Custom first-order sensor | First order | Time constant = 1 s |
| Custom second-order sensor | Second order | Natural frequency = 1 Hz, damping = 0.5 |

These are example models included in the app. They should not be treated as exact specifications for every real sensor of that type.

### Time constant

- Used for first-order sensors.
- Preset values depend on the selected sensor.
- Available input range: `0.0001` to `1000 s`.

A larger time constant means the sensor takes longer to respond.

### Natural frequency

- Used for second-order sensors.
- Preset values depend on the selected sensor.
- Available input range: `0.01` to `100000 Hz`.

A higher natural frequency generally means a faster sensor response.

### Damping ratio

- Used for second-order sensors.
- Available values: `0.05` to `3.0`.

A low damping ratio can cause the sensor response to overshoot or oscillate. More damping reduces oscillation.

### Test input

Choose what the sensor is asked to measure:

- **Step:** the input suddenly changes to a new value.
- **Ramp:** the input increases steadily over time.

### Input amplitude

- Default: `100`
- Available values: `0.1` to `10000`

This sets the size of the test input. It is expressed in the display unit selected for the sensor.

The sensor models are:

```text
First order:
       1
Gs = ---------
     tau × s + 1
```

```text
Second order:
             wn²
Gs = -------------------------
     s² + 2 × zeta × wn × s + wn²
```

For the second-order sensor equation, the app converts the natural frequency from hertz to radians per second:

```text
wn = 2 × pi × fn
```

## 8. Static Characteristics settings

This page analyses calibration readings.

### Calibration file

You can upload a CSV file containing calibration values. If you do not upload a file, the app uses its built-in sample data.

The first numeric column is treated as the input. Output columns with names containing `up` are treated as rising readings, and columns containing `down` are treated as falling readings.

### Input unit

- Default label: `kPa`
- This is a text label for the input column.

### Output unit

- Default label: `mA`
- This is a text label for the output readings.

### Datasheet accuracy

- Default: `1.0%`
- Available values: `0.05%` to `20%`

This is the accuracy limit entered for comparison with the calculated calibration error. It is expressed as a percentage of full scale.

The page calculates:

- **Sensitivity:** how much the output changes for a change in input.
- **Zero offset:** the output offset when the input is zero, based on the fitted calibration line.
- **Linearity error:** how far the readings differ from the fitted straight line.
- **Hysteresis:** the difference between rising and falling readings at the same input.
- **Repeatability:** how closely repeated readings agree.
- **Dead zone:** an input range over which the output does not noticeably change.
- **Combined error:** an overall error estimate calculated from the error components.

## 9. RC and RLC Lab Validation settings

This page is for circuit experiments. It is separate from the general plant model settings.

### Circuit type

Choose:

- **RC:** a resistor-capacitor circuit.
- **RLC:** a resistor-inductor-capacitor circuit.

### Resistance (R)

- RC default: `10,000 ohms`
- RLC default: `300 ohms`
- Available values: `1` to `10,000,000 ohms`

Increasing resistance changes the charging or damping behaviour of the circuit.

### Capacitance (C)

- Default: `100 nF`
- Available values: `0.1` to `1,000,000 nF`

A larger capacitor generally makes the RC circuit respond more slowly.

### Inductance (L)

This setting appears for the RLC circuit.

- Default: `10 mH`
- Available values: `0.01` to `10,000 mH`

Inductance affects the natural frequency and damping of the RLC response.

### Inductor DC resistance

- Default: `0 ohms`
- Available values: `0` to `1000 ohms`

A real inductor has some winding resistance. This setting allows that resistance to be included in the model.

### Function-generator source resistance

The checkbox includes or excludes a `50 ohm` source resistance.

When enabled, the model adds 50 ohms to the series resistance.

The total resistance used by the circuit model is:

```text
Total resistance = R + inductor resistance + source resistance
```

### RC equation

For the capacitor output:

```text
             1
G(s) = ----------------
       Total R × C × s + 1
```

### RLC equation

For the capacitor output:

```text
                    1
G(s) = --------------------------------
       L × C × s² + Total R × C × s + 1
```

The app also calculates the RLC natural frequency and damping ratio:

```text
Natural frequency = 1 / sqrt(L × C)

Damping ratio = (Total R / 2) × sqrt(C / L)
```

### Oscilloscope CSV settings

When you upload oscilloscope data, the app provides controls for:

- Number of header rows to skip (default `0`, range `0` to `50`).
- Time column.
- Optional input channel, CH1.
- Output channel, CH2.
- Step time, used when no input channel is selected.

The default time column is the first numeric column. CH2 defaults to the last numeric column. CH1 defaults to the third numeric column when enough numeric columns are available; otherwise it can be left unselected.

The app can generate a sample capture if no oscilloscope file is uploaded. That sample is simulated data, not a real measurement.

## 10. Your Data settings

Upload a CSV file containing recorded control-system data.

You can select:

- **Time column:** when each reading was recorded.
- **Process variable:** the measured output of the system.
- **Setpoint column:** the target value, if it is included in the file.
- **Controller output:** the controller or actuator signal, if it is included.

If the CSV does not contain a setpoint column, the app lets you enter the step time and new setpoint value.

The initial suggested columns are based on the numeric columns found in the uploaded file. Always check the selections before analysing the data.

## 11. Theory page settings

The Theory page has a small second-order response example.

| Setting | Default | Available values | What it changes |
|---|---:|---:|---|
| Damping ratio | 0.4 | 0.05 to 2.0 | Changes how much the example response oscillates. |
| Natural frequency | 3 rad/s | 0.5 to 10 rad/s | Changes how quickly the example responds. |

These controls are for the learning example. They do not change the main Overview plant settings.

## 12. What the response measurements mean

| Measurement | Easy explanation |
|---|---|
| Overshoot | How much the output goes above its final value. |
| Rise time | How long the output takes to go from 10% to 90% of its final change. |
| Settling time | How long it takes for the output to stay inside the selected settling band. |
| Delay time | How long it takes to reach 50% of the final change. |
| Peak time | When the highest point of the response occurs. |
| Steady-state error | The remaining difference between the target and the final output. |
| IAE | Adds up the size of the error over time. |
| ISE | Adds up the square of the error over time. |
| ITAE | Gives more weight to errors that remain for a long time. |
| Gain margin | Indicates how much the loop gain could increase before reaching the stability limit, based on the frequency-response estimate. |
| Phase margin | Indicates how much additional phase lag the loop could tolerate at the gain crossover frequency, based on the estimate. |

For an ideal underdamped second-order system, theoretical percentage overshoot is:

```text
             -pi × zeta
             -----------
             sqrt(1-zeta²)

%OS = 100 × e
```

This equation applies when the damping ratio is greater than zero and less than one.

## A final note

The numbers shown in the app are simulation or data-analysis results. They depend on the model, the settings and the quality of any uploaded measurements. Use them to learn and compare responses, and check the assumptions before using them in a real engineering design.
