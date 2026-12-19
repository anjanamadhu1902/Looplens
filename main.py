"""
LoopLens - Step-Response, Sensor Dynamics and Calibration Analyzer
Run:  streamlit run looplens_app.py
"""
import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy import signal, optimize

st.set_page_config(page_title="LoopLens", page_icon="📈", layout="wide")
N_FILT = 10.0  # derivative filter: Tf = Kd / (Kp * N)
trapz = getattr(np, "trapezoid", None) or np.trapz


# ============================ 1. PLANT + PID SIMULATOR ============================
def build_plant(cfg):
    kind, K, p1, p2, delay = cfg
    if kind == "Second-order":      # K wn^2 / (s^2 + 2 z wn s + wn^2)
        num, den = [K * p1 ** 2], [1, 2 * p2 * p1, p1 ** 2]
    elif kind == "FOPDT":           # K / (tau s + 1)  e^(-theta s)
        num, den = [K], [p1, 1]
    else:                           # Third-order: K / (tau s + 1)^3
        num, den = [K], list(np.polymul(np.polymul([p1, 1], [p1, 1]), [p1, 1]))
    return np.array(num, float), np.array(den, float), float(delay)


def simulate(cfg, gains, T=20.0, dt=0.01, sp=1.0, step_t=1.0, noise=0.0,
             dist=0.0, dist_t=10.0, umin=-10.0, umax=10.0, seed=1):
    """Discrete closed loop: PID (derivative-on-measurement, filtered, anti-windup) + plant."""
    num, den, delay = build_plant(cfg)
    A, B, C, D = signal.tf2ss(num, den)
    Ad, Bd, Cd, _, _ = signal.cont2discrete((A, B, C, D), dt, method="zoh")
    kp, ki, kd = gains
    n = int(T / dt) + 1
    t = np.arange(n) * dt
    r = np.where(t >= step_t, sp, 0.0)
    rng = np.random.default_rng(seed)
    nd = int(round(delay / dt))
    buf = [0.0] * nd
    x = np.zeros((A.shape[0], 1))
    ym, u, yt_all = np.zeros(n), np.zeros(n), np.zeros(n)
    I = Dterm = prev = 0.0
    Tf = kd / (max(kp, 1e-6) * N_FILT)
    for k in range(n):
        yt = (Cd @ x).item()
        meas = yt + noise * rng.standard_normal()
        e = r[k] - meas
        if kd > 0:
            Dterm = (Tf * Dterm - kd * (meas - prev)) / (Tf + dt)
        prev = meas
        uu = kp * e + I + Dterm
        us = min(max(uu, umin), umax)
        I += (ki * e + (us - uu) / 0.5) * dt          # back-calculation anti-windup
        up = us + (dist if t[k] >= dist_t else 0.0)
        if nd:
            buf.append(up)
            up = buf.pop(0)
        x = Ad @ x + Bd * up
        ym[k], u[k], yt_all[k] = meas, us, yt
    return t, r, ym, u, yt_all


def smooth(y, w):
    return signal.savgol_filter(y, w, 2) if w >= 3 and len(y) > w else y


# ============================ 2. METRICS ENGINE ============================
def step_metrics(t, y, r, band=0.02, t_end=None):
    dr = np.abs(np.diff(r))
    if len(dr) == 0 or dr.max() <= 0:
        return None
    steps = np.where(dr > 0.2 * dr.max())[0]
    k0 = steps[0] + 1
    end = steps[1] + 1 if len(steps) > 1 else len(t)
    if t_end is not None:
        end = min(end, int(np.searchsorted(t, t_end)))
    if end - k0 < 10:
        return None
    y0 = float(np.mean(y[max(0, k0 - 5):k0]))
    t0, target = t[k0], r[k0]
    tt, ys = t[k0:end] - t0, y[k0:end]
    yf = float(np.mean(ys[-max(3, len(ys) // 10):]))
    A = yf - y0
    if abs(A) < 1e-9:
        return None
    yn = (ys - y0) / A

    def cross(level):
        idx = np.where(yn >= level)[0]
        if len(idx) == 0:
            return np.nan
        i = idx[0]
        return tt[0] if i == 0 else float(np.interp(level, [yn[i - 1], yn[i]], [tt[i - 1], tt[i]]))

    i_pk = int(np.argmax(yn))
    os_ = max(0.0, (yn[i_pk] - 1) * 100)
    t10, t50, t90 = cross(.1), cross(.5), cross(.9)
    outside = np.abs(yn - 1) > band
    if not outside.any():
        tset = 0.0
    else:
        last = np.where(outside)[0][-1]
        tset = np.nan if last >= len(yn) - 1 else float(tt[last + 1])
    pks, _ = signal.find_peaks(yn, prominence=0.02)
    over = [yn[i] - 1 for i in pks if yn[i] > 1]
    zeta = np.nan
    if os_ > 0.05:
        L = np.log(os_ / 100)
        zeta = -L / np.sqrt(np.pi ** 2 + L ** 2)
    e = target - ys
    return dict(
        os=os_, tr=(t90 - t10) if not (np.isnan(t10) or np.isnan(t90)) else np.nan,
        td=t50, tp=float(tt[i_pk]) if os_ > 0.05 else np.nan, ts=tset,
        sse=abs(target - yf) / abs(A) * 100, zeta=zeta, nosc=len(over),
        decay=(over[1] / over[0]) if len(over) >= 2 and over[0] > 0 else np.nan,
        iae=float(trapz(np.abs(e), tt)), ise=float(trapz(e ** 2, tt)),
        itae=float(trapz(tt * np.abs(e), tt)),
        mk=dict(t0=t0, y0=y0, yf=yf, target=target, A=A, t10=t10, t90=t90, tset=tset,
                tpk=t0 + tt[i_pk], ypk=y0 + yn[i_pk] * A),
        seg=(tt, yn),
    )


def margins(plant, g):
    """Gain / phase margin of L(s) = C(s) P(s) e^(-s*theta) from the frequency response."""
    num, den, delay = plant
    kp, ki, kd = g
    w = np.logspace(-3, 3, 5000)
    s = 1j * w
    P = np.polyval(num, s) / np.polyval(den, s) * np.exp(-s * delay)
    Tf = kd / (max(kp, 1e-6) * N_FILT)
    Cc = kp + ki / s + kd * s / (1 + Tf * s)
    L = Cc * P
    mag, ph = np.abs(L), np.unwrap(np.angle(L)) * 180 / np.pi
    gc = np.where(np.diff(np.sign(mag - 1)))[0]
    pc = np.where(np.diff(np.sign(ph + 180)))[0]
    pm = 180 + ph[gc[-1]] if len(gc) else np.nan
    gm = -20 * np.log10(mag[pc[0]]) if len(pc) else np.inf
    return pm, gm


def score(m, sp):
    def part(v, lim):
        return 0.0 if np.isnan(v) else float(np.clip(1 - max(0, v / lim - 1), 0, 1))
    parts = [part(m["os"], sp["os"]), part(m["ts"], sp["ts"]),
             part(m["tr"], sp["tr"]), part(m["sse"], sp["sse"])]
    return 100 * float(np.mean(parts))


def diagnose(m, sp, sat_frac):
    tips = []
    if np.isnan(m["ts"]):
        tips.append("🔴 Response never settles in the window: possible instability or sustained oscillation. "
                    "Reduce Kp / Ki, or lengthen the simulation time.")
    if m["os"] > sp["os"]:
        tips.append(f"🟠 Overshoot {m['os']:.1f}% exceeds {sp['os']}%. Reduce Kp or Ki, or add some Kd.")
    if not np.isnan(m["tr"]) and m["tr"] > sp["tr"]:
        tips.append("🟠 Rise time is too slow. Increase Kp (or Ki for lag-dominated plants).")
    if np.isnan(m["tr"]):
        tips.append("🟠 Response never reaches 90% of its final value. Increase Kp or Ki.")
    if m["sse"] > sp["sse"]:
        tips.append("🟠 Steady-state error is high. Add or increase Ki, or check for actuator saturation.")
    if m["nosc"] >= 3:
        tips.append(f"🟡 {m['nosc']} oscillation peaks: the loop is lightly damped. Lower the loop gain.")
    if sat_frac > 0.05:
        tips.append(f"🟡 Actuator saturated {sat_frac * 100:.0f}% of the time. Anti-windup is active, but "
                    "consider smaller gains or a ramped setpoint.")
    return tips or ["🟢 All specifications are met. Nice tuning."]


# ============================ 3. IDENTIFICATION & TUNING ============================
def fit_fopdt(t, y):
    K0 = y[-1] if abs(y[-1]) > 1e-9 else 1.0
    i = int(np.argmax(np.abs(y) >= 0.632 * abs(K0)))
    tau0 = max(t[i], 1e-2)
    f = lambda p: p[0] * (1 - np.exp(-np.clip(t - p[2], 0, None) / p[1])) - y
    res = optimize.least_squares(f, [K0, tau0, 0.05 * tau0],
                                 bounds=([-1e3, 1e-3, 0.0], [1e3, 1e3, t[-1] / 2]))
    return res.x


def classic_rules(K, tau, th):
    th = max(th, 0.02 * tau)
    out = {}
    kp = 1.2 * tau / (K * th); out["Ziegler-Nichols"] = (kp, kp / (2 * th), kp * 0.5 * th)
    kp = (tau / (K * th)) * (4 / 3 + th / (4 * tau))
    ti = th * (32 + 6 * th / tau) / (13 + 8 * th / tau)
    td = 4 * th / (11 + 2 * th / tau)
    out["Cohen-Coon"] = (kp, kp / ti, kp * td)
    lam = max(th, 0.3 * tau)
    kp = (tau + th / 2) / (K * (lam + th / 2)); ti = tau + th / 2; td = tau * th / (2 * tau + th)
    out["IMC / Lambda"] = (kp, kp / ti, kp * td)
    return out


def eval_gains(cfg, g, S, band):
    t, r, y, u, _ = simulate(cfg, g, **S)
    return t, y, step_metrics(t, y, r, band)


def autotune(cfg, x0, S, band, os_max):
    S2 = dict(S, dt=max(S["dt"], 0.02))

    def cost(lg):
        g = np.clip(np.exp(lg), 1e-4, 200)
        t, r, y, u, _ = simulate(cfg, g, **S2)
        if not np.all(np.isfinite(y)) or np.abs(y).max() > 1e4:
            return 1e6
        m = step_metrics(t, y, r, band)
        if m is None:
            return 1e6
        return m["itae"] + 0.5 * max(0, m["os"] - os_max) + (50 if np.isnan(m["ts"]) else 0)

    res = optimize.minimize(cost, np.log(np.maximum(x0, 1e-2)), method="Nelder-Mead",
                            options=dict(maxiter=150, xatol=1e-2, fatol=1e-3))
    return tuple(float(v) for v in np.clip(np.exp(res.x), 1e-4, 200))


@st.cache_data(show_spinner=False)
def tuning_map(cfg, kd, kps, kis, S, band, metric):
    Z = np.full((len(kis), len(kps)), np.nan)
    for i, ki in enumerate(kis):
        for j, kp in enumerate(kps):
            t, r, y, u, _ = simulate(cfg, (kp, ki, kd), **dict(S))
            m = step_metrics(t, y, r, band) if np.all(np.isfinite(y)) else None
            if m is not None and np.abs(y).max() < 1e3:
                Z[i, j] = m[metric]
    return Z


def fit_second_order(tt, yn):
    tu = np.linspace(0, tt[-1], min(len(tt), 400))
    yu = np.interp(tu, tt, yn)
    t50 = tu[int(np.argmax(yu >= 0.5))] if (yu >= .5).any() else tu[-1] / 4
    def model(p):
        w, z = p
        return signal.step(([w * w], [1, 2 * z * w, w * w]), T=tu)[1]
    res = optimize.least_squares(lambda p: model(p) - yu, [1.5 / max(t50, 1e-3), 0.5],
                                 bounds=([1e-3, 0.02], [1e3, 5.0]))
    return res.x, tu, model(res.x)



# ============================ 4. HELPERS FOR NEW PAGES ============================
import math
from contextlib import contextmanager
from pathlib import Path

# Ask Streamlit for a dark theme (read at launch, so it applies from the next start)
try:
    _cfg = Path(".streamlit/config.toml")
    if not _cfg.exists():
        _cfg.parent.mkdir(exist_ok=True)
        _cfg.write_text('[theme]\nbase="dark"\nprimaryColor="#e4e4e7"\nbackgroundColor="#0b0b0c"\n'
                        'secondaryBackgroundColor="#121214"\ntextColor="#f4f4f5"\n')
except Exception:
    pass


def fmt(x, unit="", d=2):
    return "—" if x is None or (isinstance(x, (float, np.floating)) and np.isnan(x)) else f"{x:.{d}f}{unit}"


def eng(x, unit="s"):
    """Engineering notation: 0.0025 -> '2.5 ms'."""
    if x is None or (isinstance(x, (float, np.floating)) and np.isnan(x)):
        return "—"
    if x == 0:
        return f"0 {unit}"
    for p, s in [(1, ""), (1e-3, "m"), (1e-6, "µ"), (1e-9, "n")]:
        if abs(x) >= p:
            return f"{x / p:.3g} {s}{unit}"
    return f"{x:.3g} {unit}"


def tscale(T):
    return (1e6, "µs") if T < 5e-4 else ((1e3, "ms") if T < 0.5 else (1.0, "s"))


def cross_time(tt, yn, level):
    idx = np.where(yn >= level)[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    return float(tt[0]) if i == 0 else float(np.interp(level, [yn[i - 1], yn[i]], [tt[i - 1], tt[i]]))


def padded_step(t, y, amp=1.0, frac=0.05):
    """Prepend a flat 'before the step' stretch so step_metrics() can analyse a clean step."""
    T = t[-1]
    pre = frac * T
    t2 = np.linspace(0, T + pre, len(t) + int(len(t) * frac))
    return t2, np.interp(t2 - pre, t, y, left=0.0), np.where(t2 >= pre, amp, 0.0)


# ============================ 5. UI KIT (dark, monochrome bento) ============================
CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap');
:root{--card:#121214;--line:rgba(255,255,255,.08);--mut:#8b8b93;--ok:#4ade80;--bad:#f87171;--warn:#fbbf24;}
.stApp{background:radial-gradient(1100px 520px at 85% -8%,#1c1c20 0%,#0b0b0c 58%) fixed;color:#f4f4f5;}
.stApp,.stApp p,.stApp label,.stApp button,.stApp input,.stApp textarea,.stApp div[data-testid="stMarkdownContainer"]{font-family:'Inter',system-ui,sans-serif;}
header[data-testid="stHeader"]{background:transparent;}
footer{visibility:hidden;}
.block-container{padding-top:2.2rem;max-width:1360px;}
section[data-testid="stSidebar"]{background:#0e0e10;border-right:1px solid var(--line);}
section[data-testid="stSidebar"] [data-testid="stVerticalBlock"]{gap:.3rem;}
div[class*="st-key-card"]{background:linear-gradient(180deg,rgba(255,255,255,.04),rgba(255,255,255,.012));border:1px solid var(--line);border-radius:18px;padding:18px 20px;box-shadow:inset 0 1px 0 rgba(255,255,255,.05);}
.ph{margin:0 0 22px;}
.ph .t{font-size:32px;font-weight:600;letter-spacing:-.025em;color:#fff;line-height:1.15;}
.ph .s{color:var(--mut);font-size:14px;margin-top:6px;}
.ct{font-size:15px;font-weight:600;color:#fff;letter-spacing:-.01em;}
.cs{color:var(--mut);font-size:12.5px;margin:2px 0 12px;line-height:1.45;}
.stat .lab{color:var(--mut);font-size:13px;display:flex;justify-content:space-between;align-items:center;gap:8px;}
.stat .val{font-size:32px;font-weight:600;letter-spacing:-.025em;margin:8px 0 2px;color:#fff;line-height:1.1;}
.stat .sub{color:var(--mut);font-size:12px;}
.chip{font-size:11px;padding:2px 9px;border-radius:999px;font-weight:600;white-space:nowrap;}
.chip.ok{color:var(--ok);background:rgba(74,222,128,.12);}
.chip.bad{color:var(--bad);background:rgba(248,113,113,.12);}
.chip.warn{color:var(--warn);background:rgba(251,191,36,.12);}
.bar{height:4px;background:rgba(255,255,255,.09);border-radius:4px;margin:12px 0 7px;overflow:hidden;}
.bar i{display:block;height:100%;background:#e4e4e7;border-radius:4px;}
.bar i.bad{background:var(--bad);}
.tbl{width:100%;border-collapse:collapse;font-size:13px;}
.tbl th{color:var(--mut);font-weight:500;text-align:left;padding:8px 10px;border-bottom:1px solid var(--line);}
.tbl td{padding:10px;border-bottom:1px solid rgba(255,255,255,.05);color:#e4e4e7;}
.kv .row{display:flex;justify-content:space-between;padding:9px 0;border-bottom:1px solid rgba(255,255,255,.05);font-size:13.5px;}
.kv .row span{color:var(--mut);} .kv .row b{color:#fff;font-weight:500;}
.tip{padding:10px 12px;border-radius:11px;background:rgba(255,255,255,.03);border:1px solid var(--line);margin-bottom:8px;font-size:13.5px;color:#e4e4e7;line-height:1.45;}
.note{border:1px solid var(--line);border-radius:12px;padding:12px 14px;background:rgba(255,255,255,.03);color:#d4d4d8;font-size:13.5px;line-height:1.5;}
.navlab{color:#6b6b73;font-size:12px;font-weight:500;margin:18px 0 4px 10px;}
.brand{display:flex;align-items:center;gap:11px;margin:4px 0 6px 4px;}
.brand b{font-size:17px;color:#fff;letter-spacing:-.01em;} .brand small{display:block;color:var(--mut);font-size:11.5px;font-weight:400;}
.gl{display:grid;grid-template-columns:repeat(auto-fill,minmax(250px,1fr));gap:12px;}
.term{border:1px solid var(--line);border-radius:14px;padding:14px 16px;background:rgba(255,255,255,.025);}
.term b{color:#fff;font-size:14px;} .term p{color:var(--mut);margin:5px 0 0;font-size:13px;line-height:1.5;}
.stApp .stButton>button,.stApp .stDownloadButton>button{border:1px solid var(--line);background:rgba(255,255,255,.05);color:#f4f4f5;border-radius:10px;font-weight:500;}
.stApp .stButton>button:hover,.stApp .stDownloadButton>button:hover{border-color:rgba(255,255,255,.25);background:rgba(255,255,255,.09);color:#fff;}
section[data-testid="stSidebar"] .stButton>button{width:100%;justify-content:flex-start;background:transparent;border:0;color:#a1a1aa;padding:6px 10px;font-size:14px;}
section[data-testid="stSidebar"] .stButton>button p{text-align:left;}
section[data-testid="stSidebar"] .stButton>button:hover{background:rgba(255,255,255,.05);color:#fff;}
section[data-testid="stSidebar"] .stButton>button[kind="primary"],section[data-testid="stSidebar"] [data-testid="stBaseButton-primary"]{background:rgba(255,255,255,.1);color:#fff;}
[data-testid="stExpander"]{border:1px solid var(--line);border-radius:12px;background:rgba(255,255,255,.02);}
[data-baseweb="input"],[data-baseweb="select"]>div,[data-baseweb="textarea"]{background:#17171a!important;border-color:var(--line)!important;}
[data-testid="stWidgetLabel"] p{color:#a1a1aa;font-size:13px;}
div[data-testid="stSlider"],div[data-testid="stCheckbox"],div[data-testid="stRadio"],div[data-testid="stProgress"]{filter:grayscale(1) brightness(1.45);}
[data-testid="stFileUploaderDropzone"]{background:rgba(255,255,255,.03);border:1px dashed rgba(255,255,255,.18);border-radius:12px;}
hr{border-color:var(--line);}
</style>
"""
st.markdown(CSS, unsafe_allow_html=True)

CSS_ANIM = """
<style>
@property --n{syntax:'<integer>';inherits:false;initial-value:0;}
@keyframes cnt{from{--n:0}}
@keyframes sweep{from{stroke-dasharray:0 100}}
@keyframes fillbar{from{width:0}}
.ph .t{background:linear-gradient(180deg,#ffffff 10%,#aeb2bf 100%);-webkit-background-clip:text;background-clip:text;color:transparent;}
.stat .val{background:linear-gradient(180deg,#ffffff 20%,#b4b8c4 115%);-webkit-background-clip:text;background-clip:text;color:transparent;}
div[class*="st-key-card"]{border-color:rgba(196,199,210,.16);transition:border-color .3s ease,box-shadow .3s ease;}
div[class*="st-key-card"]:hover{border-color:rgba(196,199,210,.40);box-shadow:0 0 0 1px rgba(196,199,210,.10),0 16px 46px -20px rgba(196,199,210,.30),inset 0 1px 0 rgba(255,255,255,.08);}
.bar i{background:linear-gradient(90deg,#7d818e,#f3f4f8);animation:fillbar 1.1s cubic-bezier(.2,.8,.2,1) both;}
.bar i.bad{background:linear-gradient(90deg,#b45353,#f87171);}
.stApp .stButton>button,.stApp .stDownloadButton>button{transition:all .2s ease;}
section[data-testid="stSidebar"] .stButton>button{transition:background .2s,color .2s,padding-left .2s;}
section[data-testid="stSidebar"] .stButton>button:hover{padding-left:15px;}
section[data-testid="stSidebar"] .stButton>button[kind="primary"],section[data-testid="stSidebar"] [data-testid="stBaseButton-primary"]{background:linear-gradient(90deg,rgba(196,199,210,.24),rgba(196,199,210,.04));color:#fff;}
.gwrap{position:relative;max-width:250px;margin:0 auto;}
.gwrap svg{width:100%;display:block;}
.gnum{position:absolute;inset:0;display:flex;flex-direction:column;align-items:center;justify-content:center;padding-top:6px;}
.gnum .cnt{font-size:46px;font-weight:600;letter-spacing:-.03em;line-height:1;background:linear-gradient(180deg,#fff,#b4b8c4);-webkit-background-clip:text;background-clip:text;color:transparent;animation:cnt 1.4s cubic-bezier(.2,.8,.2,1) both;counter-reset:n var(--n);}
.gnum .cnt::after{content:counter(n);}
.gnum small{color:#8b8b93;font-size:12px;margin-top:6px;}
.garc{animation:sweep 1.4s cubic-bezier(.2,.8,.2,1) both;}
.meter{max-width:300px;margin:0 auto;display:block;width:100%;}
@media (prefers-reduced-motion:reduce){.garc,.cnt,.bar i{animation:none!important}}
</style>
"""
st.markdown(CSS_ANIM, unsafe_allow_html=True)

_cards = [0]


@contextmanager
def card():
    _cards[0] += 1
    with st.container(key=f"card_{_cards[0]}"):
        yield


def head(title_, sub=""):
    st.markdown(f'<div class="ph"><div class="t">{title_}</div><div class="s">{sub}</div></div>', unsafe_allow_html=True)


def title(t_, s_=""):
    st.markdown(f'<div class="ct">{t_}</div><div class="cs">{s_}</div>', unsafe_allow_html=True)


def chip(txt, kind_="ok"):
    return f'<span class="chip {kind_}">{txt}</span>'


def stat(label, value, chip_txt=None, ok=True, sub="", ratio=None):
    c_ = chip(chip_txt, "ok" if ok else "bad") if chip_txt else ""
    bar = ""
    if ratio is not None:
        bar = f'<div class="bar"><i class="{"" if ratio <= 1 else "bad"}" style="width:{min(ratio, 1) * 100:.0f}%"></i></div>'
    return (f'<div class="stat"><div class="lab"><span>{label}</span>{c_}</div>'
            f'<div class="val">{value}</div>{bar}<div class="sub">{sub}</div></div>')


def kv(rows):
    return '<div class="kv">' + "".join(f'<div class="row"><span>{a}</span><b>{b}</b></div>' for a, b in rows) + "</div>"


def table_html(df):
    h_ = "".join(f"<th>{c}</th>" for c in df.columns)
    b_ = "".join("<tr>" + "".join(f"<td>{v}</td>" for v in row) + "</tr>" for row in df.itertuples(index=False))
    return f'<table class="tbl"><thead><tr>{h_}</tr></thead><tbody>{b_}</tbody></table>'


def note(txt):
    st.markdown(f'<div class="note">{txt}</div>', unsafe_allow_html=True)


def gauge_svg(v, label="out of 100"):
    cx = cy = 110
    R = 86
    a0, sweep = 135, 270
    pt = lambda a, r_: (cx + r_ * math.cos(math.radians(a)), cy + r_ * math.sin(math.radians(a)))
    v = float(np.clip(v, 0, 100))
    ticks = ""
    for i in range(41):
        a = a0 + sweep * i / 40
        x1, y1 = pt(a, R + 9)
        x2, y2 = pt(a, R + (20 if i % 5 == 0 else 14))
        op = 1 if i / 40 <= v / 100 else .2
        ticks += (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#d9dbe3" '
                  f'stroke-opacity="{op}" stroke-width="{2 if i % 5 == 0 else 1}"/>')
    xs, ys_ = pt(a0, R)
    xe_, ye_ = pt(a0 + sweep, R)
    full = f"M{xs:.1f} {ys_:.1f} A{R} {R} 0 1 1 {xe_:.1f} {ye_:.1f}"
    defs = ('<defs><linearGradient id="sg" x1="0" y1="1" x2="1" y2="0"><stop offset="0" stop-color="#7d818e"/>'
            '<stop offset="1" stop-color="#ffffff"/></linearGradient></defs>')
    track = f'<path d="{full}" fill="none" stroke="#c4c7d2" stroke-opacity=".12" stroke-width="6" stroke-linecap="round"/>'
    arc = (f'<path class="garc" d="{full}" pathLength="100" fill="none" stroke="url(#sg)" stroke-width="6" '
           f'stroke-linecap="round" style="stroke-dasharray:{v:.2f} 100"/>') if v > 0.5 else ""
    return (f'<div class="gwrap"><svg viewBox="0 0 220 220">{defs}{ticks}{track}{arc}</svg>'
            f'<div class="gnum"><span class="cnt" style="--n:{v:.0f}"></span><small>{label}</small></div></div>')


def dark(fig, h=420):
    fig.update_layout(template="plotly_dark", paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)", height=h,
                      margin=dict(l=6, r=6, t=22, b=6), font=dict(family="Inter, sans-serif", color="#a1a1aa", size=12),
                      legend=dict(orientation="h", y=1.09, bgcolor="rgba(0,0,0,0)"))
    fig.update_xaxes(gridcolor="rgba(255,255,255,.06)", zeroline=False, linecolor="rgba(255,255,255,.12)")
    fig.update_yaxes(gridcolor="rgba(255,255,255,.06)", zeroline=False, linecolor="rgba(255,255,255,.12)")
    return fig


def show(fig):
    st.plotly_chart(fig, width="stretch", config={"displayModeBar": False})


PAL = ["#fafafa", "#c4c7d2", "#7c8190", "#e6e8ee", "#9ca1b0", "#5b6070"]


def response_fig(t, r, y, u, m, band, extra=None, height=470):
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[.74, .26], vertical_spacing=.04)
    fig.add_trace(go.Scatter(x=t, y=r, name="Setpoint", line=dict(dash="dash", color="#71717a", width=1.5)), 1, 1)
    fig.add_trace(go.Scatter(x=t, y=y, name="Process variable", line=dict(color="#fafafa", width=2.2)), 1, 1)
    if extra is not None:
        fig.add_trace(go.Scatter(x=extra[0], y=extra[1], name=extra[2], line=dict(color="#c4c7d2", dash="dot", width=2)), 1, 1)
    if u is not None:
        fig.add_trace(go.Scatter(x=t, y=u, name="Controller output", line=dict(color="#a1a1aa", width=1.6)), 2, 1)
    if m:
        mk = m["mk"]
        b_ = band * abs(mk["A"])
        fig.add_hrect(y0=mk["yf"] - b_, y1=mk["yf"] + b_, fillcolor="white", opacity=.07, line_width=0, row=1, col=1)
        if not (np.isnan(mk["t10"]) or np.isnan(mk["t90"])):
            fig.add_vrect(x0=mk["t0"] + mk["t10"], x1=mk["t0"] + mk["t90"], fillcolor="white", opacity=.06,
                          line_width=0, row=1, col=1)
        if m["os"] > 0.05:
            fig.add_trace(go.Scatter(x=[mk["tpk"]], y=[mk["ypk"]], mode="markers+text", name="Peak",
                                     text=[f"{m['os']:.1f}% overshoot"], textposition="top center",
                                     textfont=dict(color="#fff"), marker=dict(size=10, color="#c4c7d2", symbol="diamond")), 1, 1)
        if not np.isnan(mk["tset"]):
            fig.add_vline(x=mk["t0"] + mk["tset"], line_dash="dot", line_color="#71717a", row=1, col=1,
                          annotation_text=f"settled {mk['tset']:.2f}s", annotation_font_color="#a1a1aa")
    dark(fig, height)
    fig.update_xaxes(title_text="Time (s)", row=2, col=1)
    return fig


def play_idx(fig, name):
    return [i for i, tr in enumerate(fig.data) if tr.name == name][0]


def add_play(fig, draw, late=(), n_frames=70, sub=True):
    """Adds Play / Pause buttons that redraw the curves progressively, with a moving dot.
    draw = [(trace_index, x, y), ...] (first one is followed by the dot)
    late = [(trace_index, x_trigger, xs, ys), ...] (markers that appear once the curve passes x_trigger)"""
    def thin(a, k=350):
        a = np.asarray(a)
        return a if len(a) <= k else a[np.linspace(0, len(a) - 1, k).astype(int)]
    items = [(i, thin(x), thin(y)) for i, x, y in draw]
    x0, y0 = items[0][1], items[0][2]
    N0 = len(x0)
    kw = dict(row=1, col=1) if sub else {}
    fig.add_trace(go.Scatter(x=[x0[-1]], y=[y0[-1]], mode="markers", name="now", showlegend=False, hoverinfo="skip",
                             marker=dict(size=11, color="#ffffff", line=dict(color="#c4c7d2", width=3))), **kw)
    dot = len(fig.data) - 1
    frames = []
    for n in np.unique(np.linspace(3, N0, n_frames).astype(int)):
        data, idxs = [], []
        for i, xa, ya in items:
            k = max(2, int(round(n / N0 * len(xa))))
            data.append(go.Scatter(x=xa[:k], y=ya[:k]))
            idxs.append(i)
        for i, xt, xs, ys_ in late:
            ok = x0[n - 1] >= xt
            data.append(go.Scatter(x=list(xs) if ok else [], y=list(ys_) if ok else []))
            idxs.append(i)
        data.append(go.Scatter(x=[x0[n - 1]], y=[y0[n - 1]]))
        idxs.append(dot)
        frames.append(go.Frame(data=data, traces=idxs, name=str(n)))
    fig.frames = frames
    play = dict(frame=dict(duration=22, redraw=True), fromcurrent=True, transition=dict(duration=0))
    pause = dict(frame=dict(duration=0, redraw=False), mode="immediate", transition=dict(duration=0))
    fig.update_layout(
        margin=dict(t=54), legend=dict(x=1, xanchor="right", y=1.02, yanchor="bottom"),
        updatemenus=[dict(type="buttons", showactive=False, direction="left", x=0, y=1.02, xanchor="left", yanchor="bottom",
                          bgcolor="#1a1a1e", bordercolor="rgba(196,199,210,.35)", font=dict(color="#e4e4e7"),
                          pad=dict(r=4, t=2, b=2),
                          buttons=[dict(label="▶  Play", method="animate", args=[None, play]),
                                   dict(label="❚❚  Pause", method="animate", args=[[None], pause])])])
    return fig


def meter_html(frac, uid, dur=4.0):
    """Moving-coil style dial whose needle replays the simulated step response (CSS keyframes)."""
    cx, cy = 110, 128
    pt = lambda a, r_: (cx + r_ * math.sin(math.radians(a)), cy - r_ * math.cos(math.radians(a)))
    ang = lambda f: -55 + 110 * min(max(f, 0), 1.43) / 1.43
    sel = np.linspace(0, len(frac) - 1, 81).astype(int)
    kf = "".join(f"{i * 100 / 80:.2f}%{{transform:rotate({ang(frac[j]):.1f}deg)}}" for i, j in enumerate(sel))
    ticks = ""
    for i in range(29):
        a = ang(i * 0.05)
        long_ = i % 10 == 0
        x1, y1 = pt(a, 82)
        x2, y2 = pt(a, 95 if long_ else (90 if i % 5 == 0 else 87))
        ticks += f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#d9dbe3" stroke-opacity="{1 if long_ else .5}" stroke-width="{2 if long_ else 1}"/>'
        if long_:
            lx, ly = pt(a, 107)
            ticks += f'<text x="{lx:.1f}" y="{ly + 3:.1f}" text-anchor="middle" font-size="10" fill="#8b8b93" font-family="Inter,sans-serif">{int(i * 5)}</text>'
    xa_, ya_ = pt(ang(0), 88)
    xb_, yb_ = pt(ang(1.43), 88)
    scale = f'<path d="M{xa_:.1f} {ya_:.1f} A88 88 0 0 1 {xb_:.1f} {yb_:.1f}" fill="none" stroke="#c4c7d2" stroke-opacity=".25"/>'
    tx1, ty1 = pt(ang(1.0), 99)
    tx2, ty2 = pt(ang(1.0), 108)
    target = f'<line x1="{tx1:.1f}" y1="{ty1:.1f}" x2="{tx2:.1f}" y2="{ty2:.1f}" stroke="#c4c7d2" stroke-width="3" stroke-linecap="round"/>'
    needle = (f'<g style="transform-origin:110px 128px;animation:ndl{uid} {dur}s linear .4s both">'
              '<line x1="110" y1="140" x2="110" y2="46" stroke="#ffffff" stroke-width="2.6" stroke-linecap="round"/></g>')
    hub = '<circle cx="110" cy="128" r="7" fill="#1a1a1e" stroke="#c4c7d2" stroke-width="2"/>'
    return (f"<style>@keyframes ndl{uid}{{{kf}}}</style>"
            f'<svg class="meter" viewBox="0 0 220 150">{scale}{ticks}{target}{needle}{hub}</svg>')


def bump_needle():
    st.session_state.ndl = st.session_state.get("ndl", 0) + 1


# ============================ 6. SIDEBAR: NAVIGATION + PARAMETERS ============================
st.session_state.setdefault("kp", 2.0)
st.session_state.setdefault("ki", 1.0)
st.session_state.setdefault("kd", 0.2)
st.session_state.setdefault("runs", [])
st.session_state.setdefault("page", "Overview")

PAGES = [
    ("Control loops", [("Overview", ":material/space_dashboard:"), ("Tuning Lab", ":material/tune:"),
                       ("Robustness", ":material/casino:")]),
    ("Measurement", [("Sensor Dynamics", ":material/thermostat:"), ("Static Characteristics", ":material/straighten:"),
                     ("Lab Validation", ":material/science:")]),
    ("Data", [("Your Data", ":material/upload_file:")]),
    ("Learn", [("Theory", ":material/menu_book:")]),
]


def apply_gains(g):
    st.session_state.kp = float(np.clip(g[0], 0, 50))
    st.session_state.ki = float(np.clip(g[1], 0, 50))
    st.session_state.kd = float(np.clip(g[2], 0, 20))


def go_page(p):
    st.session_state.page = p


with st.sidebar:
    st.markdown('<div class="brand"><svg width="30" height="30" viewBox="0 0 30 30"><circle cx="15" cy="15" r="13" fill="none" '
                'stroke="#fff" stroke-opacity=".25" stroke-width="2"/><path d="M15 2 A13 13 0 0 1 28 15" fill="none" stroke="#fff" '
                'stroke-width="3" stroke-linecap="round"/><circle cx="15" cy="15" r="4" fill="#fff"/></svg>'
                '<div><b>LoopLens</b><small>Measurement &amp; control lab</small></div></div>', unsafe_allow_html=True)
    for sec, items in PAGES:
        st.markdown(f'<div class="navlab">{sec}</div>', unsafe_allow_html=True)
        for name_, icon_ in items:
            st.button(name_, key=f"nav_{name_}", icon=icon_, on_click=go_page, args=(name_,),
                      type="primary" if st.session_state.page == name_ else "secondary")
    st.markdown('<div class="navlab">Parameters (control loop)</div>', unsafe_allow_html=True)
    with st.expander("Plant"):
        kind = st.selectbox("Model", ["Second-order", "FOPDT", "Third-order"])
        K = st.slider("Gain K", 0.1, 10.0, 1.0, 0.1)
        if kind == "Second-order":
            p1 = st.slider("Natural freq ωn (rad/s)", 0.2, 10.0, 2.0, 0.1)
            p2 = st.slider("Damping ζ", 0.05, 2.0, 0.4, 0.05)
        else:
            p1 = st.slider("Time constant τ (s)", 0.1, 10.0, 2.0, 0.1)
            p2 = 0.0
        delay = st.slider("Dead time θ (s)", 0.0, 5.0, 0.0, 0.05)
    with st.expander("PID controller"):
        kp = st.slider("Kp", 0.0, 50.0, key="kp", step=0.05)
        ki = st.slider("Ki", 0.0, 50.0, key="ki", step=0.05)
        kd = st.slider("Kd", 0.0, 20.0, key="kd", step=0.05)
    with st.expander("Experiment"):
        T = st.slider("Duration (s)", 5, 100, 20)
        dt = st.select_slider("Time step (s)", [0.005, 0.01, 0.02, 0.05], value=0.01)
        sp_amp = st.number_input("Step size", 0.1, 100.0, 1.0)
        step_t = st.slider("Step time (s)", 0.0, 5.0, 1.0, 0.1)
        noise = st.slider("Sensor noise σ", 0.0, 0.2, 0.0, 0.005)
        dist = st.slider("Load disturbance", -2.0, 2.0, 0.0, 0.1)
        dist_t = st.slider("Disturbance time (s)", 2.0, float(T), min(float(T) * 0.6, float(T)), 0.5) if dist else T
        umin, umax = st.slider("Actuator limits", -50.0, 50.0, (-10.0, 10.0))
        sm = st.slider("Smoothing window (samples)", 1, 51, 1, 2)
        band = st.radio("Settling band", [0.02, 0.05], format_func=lambda v: f"±{int(v * 100)}%", horizontal=True)
    with st.expander("Specifications"):
        specs = dict(os=st.number_input("Max overshoot (%)", 1.0, 100.0, 10.0),
                     ts=st.number_input("Max settling time (s)", 0.1, 100.0, 10.0),
                     tr=st.number_input("Max rise time (s)", 0.05, 50.0, 2.0),
                     sse=st.number_input("Max steady-state error (%)", 0.1, 50.0, 1.0))

cfg = (kind, K, p1, p2, delay)
gains = (kp, ki, kd)
S = dict(T=float(T), dt=dt, sp=float(sp_amp), step_t=step_t, umin=umin, umax=umax)
t, r, ym, u, _ = simulate(cfg, gains, noise=noise, dist=dist, dist_t=dist_t, **S)
ys = smooth(ym, sm)
m = step_metrics(t, ys, r, band, t_end=dist_t if dist else None)


# ============================ 7. PAGE: OVERVIEW ============================
def page_overview():
    head("Overview", f"{kind} plant, PID with Kp {kp:.2f}, Ki {ki:.2f}, Kd {kd:.2f}. Step of {sp_amp:g} applied at {step_t:g} s.")
    if m is None:
        st.error("Could not detect a clean step response. Check the step time and duration.")
        return
    pm, gm = margins(build_plant(cfg), gains)
    sat = float(np.mean((u >= umax - 1e-9) | (u <= umin + 1e-9)))
    h = score(m, specs)
    okf = lambda v, lim: (not np.isnan(v)) and v <= lim
    rt = lambda v, lim: 1.5 if np.isnan(v) else v / lim
    items = [("Overshoot", fmt(m["os"], " %", 1), okf(m["os"], specs["os"]), f"Limit {specs['os']:g} %", rt(m["os"], specs["os"])),
             ("Rise time (10–90 %)", fmt(m["tr"], " s"), okf(m["tr"], specs["tr"]), f"Limit {specs['tr']:g} s", rt(m["tr"], specs["tr"])),
             ("Settling time", fmt(m["ts"], " s") if not np.isnan(m["ts"]) else "Not settled", okf(m["ts"], specs["ts"]),
              f"Limit {specs['ts']:g} s", rt(m["ts"], specs["ts"])),
             ("Steady-state error", fmt(m["sse"], " %"), okf(m["sse"], specs["sse"]), f"Limit {specs['sse']:g} %", rt(m["sse"], specs["sse"]))]
    for col, (lab, val, ok, sub, ratio) in zip(st.columns(4), items):
        with col, card():
            st.markdown(stat(lab, val, "Pass" if ok else "Fail", ok, sub, ratio), unsafe_allow_html=True)

    L, R = st.columns([2.3, 1])
    with L, card():
        title("Step response", "Setpoint and process variable, with the controller output underneath. Press Play to replay it as a live trace.")
        fig_ = response_fig(t, r, ys, u, m, band)
        add_play(fig_, [(play_idx(fig_, "Process variable"), t, ys), (play_idx(fig_, "Controller output"), t, u)],
                 late=[(play_idx(fig_, "Peak"), m["mk"]["tpk"], [m["mk"]["tpk"]], [m["mk"]["ypk"]])] if m["os"] > 0.05 else [])
        show(fig_)
    with R:
        with card():
            title("Loop health", "Score against your specifications")
            st.markdown(gauge_svg(h), unsafe_allow_html=True)
        with card():
            title("Diagnosis")
            st.markdown("".join(f'<div class="tip">{x}</div>' for x in diagnose(m, specs, sat)), unsafe_allow_html=True)

    A, B = st.columns(2)
    with A, card():
        title("Specification check")
        rows = [("Overshoot (%)", m["os"], specs["os"]), ("Settling time (s)", m["ts"], specs["ts"]),
                ("Rise time (s)", m["tr"], specs["tr"]), ("Steady-state error (%)", m["sse"], specs["sse"])]
        df = pd.DataFrame([{"Metric": n_, "Measured": fmt(v), "Limit": lim,
                            "Result": chip("Pass", "ok") if okf(v, lim) else chip("Fail", "bad")} for n_, v, lim in rows])
        st.markdown(table_html(df), unsafe_allow_html=True)
    with B, card():
        title("Detailed metrics")
        rows = [("Peak time", fmt(m["tp"], " s")),
                ("Estimated damping ζ", fmt(m["zeta"]) if not np.isnan(m["zeta"]) else "≥ 1 (no overshoot)"),
                ("Oscillation peaks", str(m["nosc"])), ("Decay ratio", fmt(m["decay"])),
                ("Delay time (50 %)", fmt(m["td"], " s")), ("Phase margin", fmt(pm, "°", 1)),
                ("Gain margin", "∞" if np.isinf(gm) else fmt(gm, " dB", 1)),
                ("IAE / ISE / ITAE", f"{m['iae']:.2f} / {m['ise']:.2f} / {m['itae']:.2f}")]
        if dist:
            mask = t >= dist_t
            err = np.abs(r[mask] - ys[mask])
            out = np.where(err > band * abs(m["mk"]["A"]))[0]
            rows.append(("Disturbance: peak deviation / recovery",
                         f"{err.max():.3f} / {(t[mask][out[-1]] - dist_t) if len(out) else 0:.2f} s"))
        st.markdown(kv(rows), unsafe_allow_html=True)

    with card():
        title("Compare runs", "Save the current tuning, change the gains, and overlay the results.")
        if st.button("Save this run"):
            st.session_state.runs.append(dict(name=f"Kp {kp:.2f} · Ki {ki:.2f} · Kd {kd:.2f}", t=t, y=ys, m=m))
        if st.session_state.runs:
            fig = go.Figure()
            fig.add_trace(go.Scatter(x=t, y=r, name="Setpoint", line=dict(dash="dash", color="#71717a")))
            for i, run in enumerate(st.session_state.runs):
                fig.add_trace(go.Scatter(x=run["t"], y=run["y"], name=run["name"], line=dict(color=PAL[(i + 1) % len(PAL)])))
            show(dark(fig, 330))
            df = pd.DataFrame([{"Run": x["name"], "Overshoot %": round(x["m"]["os"], 2), "Rise (s)": round(x["m"]["tr"], 3),
                                "Settling (s)": round(x["m"]["ts"], 3), "ITAE": round(x["m"]["itae"], 3)}
                               for x in st.session_state.runs])
            st.markdown(table_html(df), unsafe_allow_html=True)
            if st.button("Clear saved runs"):
                st.session_state.runs = []
                st.rerun()


# ============================ 8. PAGE: TUNING LAB ============================
def page_tuning():
    head("Tuning Lab", "Identify the plant, compare classic tuning rules with an optimizer, and map the Kp–Ki design space.")
    tt = np.linspace(0, S["T"], 600)
    num, den, dl = build_plant(cfg)
    yo = np.interp(tt - dl, tt, signal.step((num, den), T=tt)[1], left=0.0)
    Kf, tauf, thf = fit_fopdt(tt, yo)
    cands = {"Current": gains, **classic_rules(Kf, tauf, thf)}
    if "auto" in st.session_state:
        cands["Auto-tuned"] = st.session_state.auto
    rows, fig = [], go.Figure()
    for i, (name_, g) in enumerate(cands.items()):
        gt, gy, gm_ = eval_gains(cfg, g, S, band)
        fig.add_trace(go.Scatter(x=gt, y=gy, name=name_, line=dict(color=PAL[i % len(PAL)], width=2.4 if name_ == "Current" else 1.8)))
        if gm_:
            rows.append({"Method": name_, "Kp": round(g[0], 3), "Ki": round(g[1], 3), "Kd": round(g[2], 3),
                         "Overshoot %": round(gm_["os"], 1), "Rise (s)": fmt(gm_["tr"]), "Settling (s)": fmt(gm_["ts"]),
                         "ITAE": round(gm_["itae"], 2)})
    L, R = st.columns([1.7, 1])
    with L, card():
        title("Tuning methods compared", "Closed-loop step responses of every candidate on your plant.")
        show(dark(fig, 360))
    with R, card():
        title("Identified model", "An open-loop step test, fitted to a first-order-plus-dead-time (FOPDT) model.")
        st.markdown(kv([("Gain K", f"{Kf:.2f}"), ("Time constant τ", f"{tauf:.2f} s"), ("Dead time θ", f"{thf:.2f} s")]),
                    unsafe_allow_html=True)
        st.write("")
        if st.button("Run auto-tuner"):
            with st.spinner("Optimizing Kp, Ki, Kd on the simulated loop…"):
                st.session_state.auto = autotune(cfg, np.array(gains), S, band, specs["os"])
            st.rerun()
        st.caption("Minimizes ITAE plus an overshoot penalty.")
    with card():
        title("Results", "Apply any row to load its gains into the controller.")
        st.markdown(table_html(pd.DataFrame(rows)), unsafe_allow_html=True)
        st.write("")
        names = [n_ for n_ in cands if n_ != "Current"]
        for col, n_ in zip(st.columns(len(names)), names):
            col.button(f"Apply {n_}", on_click=apply_gains, args=(cands[n_],), key=f"apply_{n_}")
    with card():
        title("Tuning map (Kp × Ki)", "Bright = good, dark = poor, empty = unstable. The × marks your current gains.")
        metric = st.selectbox("Metric", ["os", "ts", "itae"],
                              format_func=lambda k: {"os": "Overshoot %", "ts": "Settling time", "itae": "ITAE"}[k])
        kps = tuple(np.round(np.geomspace(max(kp, .1) * .2, max(kp, .1) * 3, 9), 3))
        kis = tuple(np.round(np.geomspace(max(ki, .05) * .2, max(ki, .05) * 3, 9), 3))
        Z = tuning_map(cfg, kd, kps, kis, tuple(sorted(S.items())), band, metric)
        hm = go.Figure(go.Heatmap(z=Z, x=list(kps), y=list(kis), colorscale=[[0, "#fafafa"], [1, "#232326"]],
                                  colorbar=dict(thickness=10)))
        hm.add_trace(go.Scatter(x=[kp], y=[ki], mode="markers", marker=dict(size=13, color="#c4c7d2", symbol="x"), name="Current"))
        dark(hm, 400).update_layout(xaxis_title="Kp", yaxis_title="Ki", xaxis_type="log", yaxis_type="log")
        show(hm)


# ============================ 9. PAGE: ROBUSTNESS ============================
def page_robust():
    head("Robustness", "Real plants never match the model. Randomize the plant and see how often your tuning still meets spec.")
    with card():
        c1, c2 = st.columns(2)
        unc = c1.slider("Plant parameter uncertainty (±%)", 0, 60, 25)
        nrun = c2.slider("Number of random plants", 10, 60, 30)
        go_ = st.button("Run robustness test")
    if not go_:
        return
    rng = np.random.default_rng(7)
    fig, res = go.Figure(), []
    bar = st.progress(0.0)
    for i in range(nrun):
        f = lambda: 1 + unc / 100 * rng.uniform(-1, 1)
        c_i = (kind, K * f(), p1 * f(), (p2 * f() if kind == "Second-order" else 0.0), delay * f())
        ti, ri, yi, ui, _ = simulate(c_i, gains, **S)
        mi = step_metrics(ti, yi, ri, band)
        ok = np.all(np.isfinite(yi)) and np.abs(yi).max() < 1e3
        if i == 0:
            fig.add_trace(go.Scatter(x=ti, y=ri, name="Setpoint", line=dict(dash="dash", color="#71717a")))
        fig.add_trace(go.Scatter(x=ti, y=yi, showlegend=False, line=dict(width=1, color="#fafafa"), opacity=.28))
        if mi and ok:
            res.append(dict(os=mi["os"], ts=mi["ts"], passed=(mi["os"] <= specs["os"]) and (not np.isnan(mi["ts"])) and mi["ts"] <= specs["ts"]))
        bar.progress((i + 1) / nrun)
    bar.empty()
    if not res:
        st.error("None of the random plants gave a usable step response. Try a lower gain.")
        return
    df = pd.DataFrame(res)
    for col, (lab, val, sub) in zip(st.columns(4), [
            ("Pass rate", f"{100 * df['passed'].mean():.0f} %", "Meets overshoot and settling specs"),
            ("Worst overshoot", f"{df['os'].max():.1f} %", f"Spec {specs['os']:g} %"),
            ("Mean overshoot", f"{df['os'].mean():.1f} %", f"Over {len(df)} plants"),
            ("Did not settle", str(int(df["ts"].isna().sum())), "Unstable or too slow")]):
        with col, card():
            st.markdown(stat(lab, val, sub=sub), unsafe_allow_html=True)
    L, R = st.columns([1.7, 1])
    with L, card():
        title("Every random plant, overlaid")
        show(dark(fig, 380))
    with R, card():
        title("Overshoot distribution")
        show(dark(go.Figure(go.Histogram(x=df["os"], nbinsx=15, marker_color="#fafafa")), 380).update_layout(
            xaxis_title="Overshoot (%)", yaxis_title="Count"))


# ============================ 10. PAGE: SENSOR DYNAMICS ============================
SENSORS = {
    "Thermocouple (exposed junction, in air)": dict(o=1, p=3.0, unit="°C",
        note="A thermocouple is a first-order system: its junction needs time to heat up, so the reading lags the true temperature."),
    "RTD in a thermowell": dict(o=1, p=9.0, unit="°C",
        note="The thermowell adds thermal mass between the process and the element, so the response is slower than a bare sensor."),
    "Pressure transducer (strain-gauge)": dict(o=2, p=250.0, z=0.6, unit="kPa",
        note="A diaphragm and its fluid behave like a spring-mass system: second-order, with a natural frequency and damping."),
    "Moving-coil meter pointer": dict(o=2, p=0.6, z=0.5, unit="% FSD",
        note="The pointer, coil and control spring form a second-order system. Damping decides whether the needle overshoots."),
    "Custom first-order": dict(o=1, p=1.0, unit="units", note="Define your own time constant."),
    "Custom second-order": dict(o=2, p=1.0, z=0.5, unit="units", note="Define your own natural frequency and damping."),
}


def page_sensor():
    head("Sensor Dynamics", "How quickly and how faithfully does an instrument follow a changing input?")
    with card():
        c1, c2, c3, c4 = st.columns([1.6, 1, 1, 1])
        name_ = c1.selectbox("Sensor or instrument", list(SENSORS))
        s = SENSORS[name_]
        if s["o"] == 1:
            p = c2.number_input("Time constant τ (s)", 1e-4, 1e3, float(s["p"]), format="%.4g", key=f"p_{name_}")
            z = None
        else:
            p = c2.number_input("Natural frequency fn (Hz)", 1e-2, 1e5, float(s["p"]), format="%.4g", key=f"p_{name_}")
            z = c3.slider("Damping ratio ζ", 0.05, 3.0, float(s["z"]), 0.05, key=f"z_{name_}")
        mode = c4.radio("Test input", ["Step", "Ramp"], horizontal=True)
        amp = st.number_input(f"Input amplitude ({s['unit']})", 0.1, 1e4, 100.0)
        st.caption(s["note"])
    if s["o"] == 1:
        num_, den_ = [1.0], [p, 1.0]
    else:
        wn_ = 2 * np.pi * p
        num_, den_ = [wn_ ** 2], [1.0, 2 * z * wn_, wn_ ** 2]
    T_ = 6 / np.min(-np.roots(den_).real)
    tt = np.linspace(0, T_, 1500)
    mul, lab = tscale(T_)
    if mode == "Step":
        uin = np.full_like(tt, amp)
        yy = amp * signal.step((num_, den_), T=tt)[1]
        mm = step_metrics(*padded_step(tt, yy, amp), 0.02)
        seg_t, seg_y = mm["seg"]
        t63, t95, t99 = (cross_time(seg_t, seg_y, v) for v in (.632, .95, .99))
        zeta_txt = fmt(mm["zeta"]) if not np.isnan(mm["zeta"]) else ("Not applicable" if s["o"] == 1 else "≥ 1")
        cards_ = [("63.2 % response time", eng(t63), "Time constant for a 1st-order sensor"),
                  ("95 % response time", eng(t95), "Typical 'settled' time"), ("Rise time (10–90 %)", eng(mm["tr"]), ""),
                  ("Overshoot", fmt(mm["os"], " %", 1), "Zero for a 1st-order sensor"),
                  ("Damping ratio ζ", zeta_txt, "From the overshoot"), ("Peak time", eng(mm["tp"]), "")]
        err = (amp - yy) / amp * 100
        err_lab = "Dynamic error (% of step)"
    else:
        rate = amp / (T_ / 2)
        uin = rate * tt
        yy = signal.lsim((num_, den_), U=uin, T=tt)[1]
        lag = (uin - yy)[-1]
        th_lag = rate * (p if s["o"] == 1 else 2 * z / wn_)
        cards_ = [("Steady lag error (measured)", f"{lag:.3g} {s['unit']}", "Input minus output after settling"),
                  ("Steady lag error (theory)", f"{th_lag:.3g} {s['unit']}", "τ × rate (1st order) or 2ζ/ωn × rate"),
                  ("Lag time", eng(lag / rate), "How far behind the output runs"),
                  ("Ramp rate", f"{rate:.3g} {s['unit']}/s", "")]
        err = uin - yy
        err_lab = f"Dynamic error ({s['unit']})"
    for col, (lab_, val, sub) in zip(st.columns(len(cards_)), cards_):
        with col, card():
            st.markdown(stat(lab_, val, sub=sub), unsafe_allow_html=True)
    L, R = st.columns([1.6, 1])
    with L, card():
        title("Input vs sensor output", "The gap between the two lines is the dynamic error.")
        fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[.7, .3], vertical_spacing=.05)
        x = tt * mul
        fig.add_trace(go.Scatter(x=x, y=uin, name="Input", line=dict(dash="dash", color="#71717a")), 1, 1)
        fig.add_trace(go.Scatter(x=x, y=yy, name="Sensor output", line=dict(color="#fafafa", width=2.3)), 1, 1)
        if mode == "Step":
            for v_, n_ in ((t63, "63 %"), (t95, "95 %")):
                fig.add_vline(x=v_ * mul, line_dash="dot", line_color="#71717a", row=1, col=1,
                              annotation_text=n_, annotation_font_color="#a1a1aa")
        fig.add_trace(go.Scatter(x=x, y=err, name="Dynamic error", fill="tozeroy", line=dict(color="#c4c7d2"),
                                 fillcolor="rgba(196,199,210,.12)"), 2, 1)
        dark(fig, 480).update_xaxes(title_text=f"Time ({lab})", row=2, col=1)
        fig.update_yaxes(title_text=err_lab, row=2, col=1)
        add_play(fig, [(1, x, yy), (2, x, err)])
        show(fig)
    with R:
        with card():
            title("Live dial", "The needle replays the simulated response in slow motion.")
            if mode == "Step":
                st.markdown(meter_html(yy / amp, st.session_state.get("ndl", 0)), unsafe_allow_html=True)
                st.caption(f"1 second on screen = {eng(T_ / 4)} real time. The mark on the scale is the input value.")
                st.button("Replay needle", on_click=bump_needle, key="replay_needle")
            else:
                note("The dial replays a step input. Set the test input to Step to see it.")
    with R, card():
        title("Damping explorer", "Normalised second-order step responses. Around ζ = 0.7 the output is fastest with under 5 % overshoot.")
        tau_ = np.linspace(0, 14, 500)
        f2 = go.Figure()
        for zz, c_ in zip([0.2, 0.4, 0.7, 1.0, 2.0], ["#52525b", "#71717a", "#d4d4d8", "#a1a1aa", "#52525b"]):
            f2.add_trace(go.Scatter(x=tau_, y=signal.step(([1], [1, 2 * zz, 1]), T=tau_)[1], name=f"ζ = {zz}",
                                    line=dict(color=c_, width=1.6)))
        if s["o"] == 2:
            f2.add_trace(go.Scatter(x=tau_, y=signal.step(([1], [1, 2 * z, 1]), T=tau_)[1], name=f"This sensor (ζ = {z:g})",
                                    line=dict(color="#c4c7d2", width=3)))
        show(dark(f2, 330).update_layout(xaxis_title="Normalised time (ωn · t)", yaxis_title="Output / final value"))


# ============================ 11. PAGE: STATIC CHARACTERISTICS ============================
def sample_calibration():
    x = np.linspace(0, 100, 11)
    rng = np.random.default_rng(3)
    bump = lambda v: 0.00008 * v * (100 - v)
    hys = lambda v: 0.06 * np.sin(np.pi * v / 100)
    d = {"input": x}
    for k in (1, 2, 3):
        d[f"up{k}"] = 4 + 0.16 * x + bump(x) - hys(x) + rng.normal(0, 0.012, len(x))
        d[f"down{k}"] = 4 + 0.16 * x + bump(x) + hys(x) + rng.normal(0, 0.012, len(x))
    return pd.DataFrame(d)


def static_metrics(x, ups, downs):
    mu = np.mean(ups, axis=0) if ups else None
    md = np.mean(downs, axis=0) if downs else None
    mean_all = np.mean([c for c in (mu, md) if c is not None], axis=0)
    runs = ups + downs
    a, b = np.polyfit(np.tile(x, len(runs)), np.concatenate(runs), 1)
    fit = a * x + b
    span = float(mean_all.max() - mean_all.min())
    lin = float(np.max(np.abs(mean_all - fit)) / span * 100)
    hys = float(np.max(np.abs(mu - md)) / span * 100) if (mu is not None and md is not None) else np.nan
    groups = [g for g in (ups, downs) if len(g) >= 2]
    rep = float(max(np.ptp(np.array(g), axis=0).max() for g in groups) / span * 100) if groups else np.nan
    ref = mu if mu is not None else md
    idx = int(np.argmax(np.abs(ref - ref[0]) > 0.01 * span))
    comb = float(np.sqrt(sum(v ** 2 for v in (lin, hys, rep) if not np.isnan(v))))
    return dict(a=a, b=b, fit=fit, span=span, lin=lin, hys=hys, rep=rep, mu=mu, md=md, comb=comb,
                dz=float(x[idx] - x[0]) if idx > 0 else 0.0)


def page_static():
    head("Static Characteristics", "Calibration analysis: sensitivity, linearity, hysteresis, repeatability and dead zone.")
    c1, c2 = st.columns([1.5, 1])
    with c1, card():
        title("Calibration data", "One row per input value. Columns with 'up' in the name are the rising sweep, 'down' the falling sweep. Several runs are allowed.")
        upl = st.file_uploader("Upload calibration CSV", type="csv", key="cal_up")
        st.download_button("Download sample CSV", sample_calibration().to_csv(index=False), "calibration_sample.csv")
    with c2, card():
        title("Units and datasheet")
        cc1, cc2 = st.columns(2)
        iu = cc1.text_input("Input unit", "kPa")
        ou = cc2.text_input("Output unit", "mA")
        lim = st.number_input("Datasheet accuracy (± % of full scale)", 0.05, 20.0, 1.0)
    if upl is not None:
        upl.seek(0)
        df = pd.read_csv(upl).select_dtypes("number")
    else:
        df = sample_calibration()
        note("Showing a built-in sample: a pressure transmitter (0–100 kPa, 4–20 mA output) swept up and down three times.")
    df = df.sort_values(df.columns[0])
    x = df.iloc[:, 0].to_numpy(float)
    ups = [df[c].to_numpy(float) for c in df.columns[1:] if "up" in c.lower()]
    downs = [df[c].to_numpy(float) for c in df.columns[1:] if "down" in c.lower()]
    if not (ups or downs) or len(x) < 4:
        st.error("Name the output columns with 'up' and/or 'down' (for example up1, down1), with at least 4 input values.")
        return
    sm_ = static_metrics(x, ups, downs)
    ok_ = lambda v: (not np.isnan(v)) and v <= lim
    row1 = [("Input range", f"{x.min():g} – {x.max():g}", iu), ("Output span", f"{sm_['span']:.3g}", ou),
            ("Sensitivity", f"{sm_['a']:.4g}", f"{ou} per {iu}"), ("Zero offset", f"{sm_['b']:.3g}", f"{ou} at zero input")]
    for col, (lab, val, sub) in zip(st.columns(4), row1):
        with col, card():
            st.markdown(stat(lab, val, sub=sub), unsafe_allow_html=True)
    row2 = [("Linearity error", fmt(sm_["lin"], " % FS"), ok_(sm_["lin"])), ("Hysteresis", fmt(sm_["hys"], " % FS"), ok_(sm_["hys"])),
            ("Repeatability", fmt(sm_["rep"], " % FS"), ok_(sm_["rep"])), ("Dead zone", f"{sm_['dz']:.3g} {iu}", sm_["dz"] == 0)]
    for col, (lab, val, ok) in zip(st.columns(4), row2):
        with col, card():
            st.markdown(stat(lab, val, "Within limit" if ok else "Check", ok,
                             f"Limit ±{lim:g} % FS" if lab != "Dead zone" else "Input range with no response"), unsafe_allow_html=True)
    L, R = st.columns(2)
    with L, card():
        title("Calibration curve", "Best-fit straight line through all readings.")
        fig = go.Figure()
        for i, yv in enumerate(ups):
            fig.add_trace(go.Scatter(x=x, y=yv, mode="markers", name="Up sweep", legendgroup="u", showlegend=i == 0,
                                     marker=dict(color="#fafafa", size=7)))
        for i, yv in enumerate(downs):
            fig.add_trace(go.Scatter(x=x, y=yv, mode="markers", name="Down sweep", legendgroup="d", showlegend=i == 0,
                                     marker=dict(color="#c4c7d2", size=7, symbol="square")))
        fig.add_trace(go.Scatter(x=x, y=sm_["fit"], name="Best-fit line", line=dict(color="#71717a", dash="dash")))
        show(dark(fig, 400).update_layout(xaxis_title=f"Input ({iu})", yaxis_title=f"Output ({ou})"))
    with R, card():
        title("Deviation from the best-fit line", "A bow shows non-linearity. The gap between the two curves is hysteresis.")
        fig = go.Figure()
        if sm_["mu"] is not None:
            fig.add_trace(go.Scatter(x=x, y=sm_["mu"] - sm_["fit"], name="Up sweep (mean)", line=dict(color="#fafafa", width=2.2)))
        if sm_["md"] is not None:
            fig.add_trace(go.Scatter(x=x, y=sm_["md"] - sm_["fit"], name="Down sweep (mean)", line=dict(color="#c4c7d2", width=2.2)))
        show(dark(fig, 400).update_layout(xaxis_title=f"Input ({iu})", yaxis_title=f"Error ({ou})"))
    with card():
        title("Overall accuracy estimate")
        st.markdown(kv([("Combined error (root-sum-square of linearity, hysteresis, repeatability)", fmt(sm_["comb"], " % FS")),
                        ("Datasheet limit", f"± {lim:g} % FS"),
                        ("Verdict", chip("Meets datasheet", "ok") if sm_["comb"] <= lim else chip("Exceeds datasheet", "bad"))]),
                    unsafe_allow_html=True)


# ============================ 12. PAGE: LAB VALIDATION ============================
def circuit_theory(num_, den_):
    T_ = 8 / np.min(-np.roots(den_).real)
    tu = np.linspace(0, T_, 1500)
    return step_metrics(*padded_step(tu, signal.step((num_, den_), T=tu)[1]), 0.02)


def dso_sample(num_, den_):
    """Simulated scope capture: components deviate a little from nominal, plus noise."""
    th = 8 / np.min(-np.roots(den_).real)
    tt = np.linspace(-0.25 * th, 2.25 * th, 5000)
    inp = np.where((tt >= 0) & (tt < th), 5.0, 0.0)
    out = signal.lsim((num_, den_), U=inp, T=tt - tt[0])[1]
    rng = np.random.default_rng(5)
    return pd.DataFrame({"time": tt, "ch1_input": inp + rng.normal(0, .01, len(tt)), "ch2_output": out + rng.normal(0, .01, len(tt))})


def page_lab():
    head("Lab Validation", "Build an RC or RLC circuit, capture its step response on your oscilloscope, and compare it with theory.")
    c1, c2 = st.columns([1, 1.25])
    with c1, card():
        title("1. Circuit under test", "Square wave from the function generator. Output is measured across the capacitor.")
        rc = st.radio("Circuit", ["RC (first order)", "RLC (second order)"], horizontal=True).startswith("RC")
        R_ = st.number_input("Resistance R (Ω)", 1.0, 1e7, 10000.0 if rc else 300.0, key=f"R_{rc}")
        C_ = st.number_input("Capacitance C (nF)", 0.1, 1e6, 100.0, key=f"C_{rc}") * 1e-9
        L_, dcr = 0.0, 0.0
        if not rc:
            L_ = st.number_input("Inductance L (mH)", 0.01, 1e4, 10.0) * 1e-3
            dcr = st.number_input("Inductor DC resistance (Ω)", 0.0, 1e3, 0.0)
        src = st.checkbox("Include 50 Ω generator source resistance", True)
        Rt = R_ + dcr + (50.0 if src else 0.0)
        num_ = [1.0]
        den_ = [Rt * C_, 1.0] if rc else [L_ * C_, Rt * C_, 1.0]
        th_m = circuit_theory(num_, den_)
        if rc:
            tau_th = Rt * C_
            st.markdown(kv([("Time constant τ = RC", eng(tau_th)), ("Expected rise time", eng(th_m["tr"])),
                            ("Expected settling (2 %)", eng(th_m["ts"]))]), unsafe_allow_html=True)
        else:
            wn_th = 1 / np.sqrt(L_ * C_)
            z_th = (Rt / 2) * np.sqrt(C_ / L_)
            st.markdown(kv([("Natural frequency", f"{wn_th / (2 * np.pi):.4g} Hz"), ("Damping ratio ζ", f"{z_th:.3f}"),
                            ("Expected overshoot", fmt(th_m["os"], " %", 1)), ("Expected settling (2 %)", eng(th_m["ts"]))]),
                        unsafe_allow_html=True)
    with c2, card():
        title("2. Oscilloscope capture", "Export the capture from your DSO as CSV: time, CH1 (generator) and CH2 (capacitor).")
        upl = st.file_uploader("Upload DSO CSV", type="csv", key="dso_up")
        skip = st.number_input("Header rows to skip", 0, 50, 0)
        st.download_button("Download a sample capture of this circuit", dso_sample(num_, den_).to_csv(index=False), "dso_sample.csv")
        with st.expander("Lab guide: suggested values and steps"):
            st.markdown("""
- **RC:** R = 10 kΩ, C = 100 nF gives τ = 1 ms. Use a 100 Hz square wave, 0–5 V.
- **RLC:** L = 10 mH, C = 100 nF, R = 300 Ω gives ζ ≈ 0.55 (including the 50 Ω generator resistance). Use a 500 Hz square wave. Try R = 100 Ω for heavy ringing and R ≈ 630 Ω for critical damping.
1. Set the function generator to a square wave and connect it to the circuit.
2. Probe CH1 at the generator side and CH2 across the capacitor. Use the same probe attenuation on both.
3. Trigger on the rising edge of CH1 and make one full response fill the screen.
4. Save the waveform as CSV on a USB drive and upload it here.
""")
    if upl is not None:
        upl.seek(0)
        dfl = pd.read_csv(upl, skiprows=int(skip)).select_dtypes("number")
        if dfl.shape[1] < 2:
            st.error("Need at least a time column and one voltage column. Try changing 'Header rows to skip'.")
            return
        cols = list(dfl.columns)
        with card():
            q1, q2, q3 = st.columns(3)
            tc = q1.selectbox("Time column", cols, index=0)
            ic = q2.selectbox("CH1 input (optional)", ["(none)"] + cols, index=2 if len(cols) > 2 else 0)
            oc = q3.selectbox("CH2 output", cols, index=len(cols) - 1)
        tl, yl = dfl[tc].to_numpy(float), dfl[oc].to_numpy(float)
        inp = dfl[ic].to_numpy(float) if ic != "(none)" else None
    else:
        # make the "measured" data differ slightly from the nominal theory, like real components
        den_real = [Rt * 1.03 * C_ * 0.95, 1.0] if rc else [L_ * 0.97 * C_ * 0.95, Rt * 1.03 * C_ * 0.95, 1.0]
        dfl = dso_sample(num_, den_real)
        tl, yl, inp = dfl["time"].to_numpy(), dfl["ch2_output"].to_numpy(), dfl["ch1_input"].to_numpy()
        note("No file uploaded yet, so this shows a simulated capture of your circuit with components a few percent off nominal.")
    if inp is not None:
        lo, hi = np.percentile(inp, 5), np.percentile(inp, 95)
        ref = np.where(inp > (lo + hi) / 2, hi, lo)
    else:
        with card():
            ts_in = st.number_input("Step time (s)", value=float(tl[0]))
            ref = np.where(tl >= ts_in, float(np.percentile(yl, 95)), float(yl[0]))
    mm = step_metrics(tl, smooth(yl, 5), ref, 0.02)
    if mm is None:
        st.error("No clear step found in the capture. Check the column choices.")
        return
    seg_t, seg_y = mm["seg"]
    t63 = cross_time(seg_t, seg_y, .632)

    def cmp_row(label, th, me, f, absd=False):
        if any(v is None or np.isnan(v) for v in (th, me)):
            return {"Quantity": label, "Theory": f(th) if th is not None else "—", "Measured": "—", "Difference": "—", "Match": "—"}
        if absd:
            d = me - th
            kind_ = "ok" if abs(d) <= 3 else ("warn" if abs(d) <= 8 else "bad")
            dtxt = f"{d:+.1f} pts"
        else:
            d = (me - th) / th * 100
            kind_ = "ok" if abs(d) <= 10 else ("warn" if abs(d) <= 25 else "bad")
            dtxt = f"{d:+.1f} %"
        return {"Quantity": label, "Theory": f(th), "Measured": f(me), "Difference": dtxt,
                "Match": chip({"ok": "Good", "warn": "Fair", "bad": "Check"}[kind_], kind_)}

    rows = []
    if rc:
        rows.append(cmp_row("Time constant τ (63.2 %)", tau_th, t63, eng))
    else:
        z_me = mm["zeta"] if mm["os"] > 0.05 else np.nan
        wn_me = (np.pi / mm["tp"]) / np.sqrt(1 - z_me ** 2) if not np.isnan(z_me) and not np.isnan(mm["tp"]) else np.nan
        rows.append(cmp_row("Damping ratio ζ", z_th, z_me, lambda v: f"{v:.3f}"))
        rows.append(cmp_row("Natural frequency", wn_th / (2 * np.pi), wn_me / (2 * np.pi) if not np.isnan(wn_me) else np.nan,
                            lambda v: f"{v:.4g} Hz"))
        rows.append(cmp_row("Peak time", th_m["tp"], mm["tp"], eng))
    rows.append(cmp_row("Overshoot", th_m["os"], mm["os"], lambda v: f"{v:.1f} %", absd=True))
    rows.append(cmp_row("Rise time (10–90 %)", th_m["tr"], mm["tr"], eng))
    rows.append(cmp_row("Settling time (2 %)", th_m["ts"], mm["ts"], eng))
    L, R = st.columns([1, 1.4])
    with L, card():
        title("Theory vs measurement")
        st.markdown(table_html(pd.DataFrame(rows)), unsafe_allow_html=True)
        st.write("")
        note("Differences of a few percent are normal: component tolerance (5–10 %), probe and cable capacitance, generator source "
             "resistance and inductor winding resistance all shift the result.")
    with R, card():
        title("Measured response with the theoretical curve")
        mk = mm["mk"]
        tu = np.linspace(0, seg_t[-1], 800)
        y_th = mk["y0"] + mk["A"] * signal.step((num_, den_), T=tu)[1]
        mul, lab = tscale(seg_t[-1])
        fig = go.Figure()
        fig.add_trace(go.Scatter(x=tl * mul, y=ref, name="Input (reference)", line=dict(dash="dash", color="#71717a")))
        fig.add_trace(go.Scatter(x=tl * mul, y=yl, name="Measured (CH2)", line=dict(color="#fafafa", width=2)))
        fig.add_trace(go.Scatter(x=(mk["t0"] + tu) * mul, y=y_th, name="Theory", line=dict(color="#c4c7d2", dash="dot", width=2.4)))
        dark(fig, 400).update_layout(xaxis_title=f"Time ({lab})", yaxis_title="Voltage (V)")
        add_play(fig, [(1, tl * mul, yl), (2, (mk["t0"] + tu) * mul, y_th)], sub=False)
        show(fig)


# ============================ 13. PAGE: YOUR DATA ============================
def page_data():
    head("Your Data", "Upload a logged control-loop response (CSV) and get the same measurements, plus a fitted second-order model.")
    with card():
        title("Upload")
        st.download_button("Download sample CSV (from the current simulation)",
                           pd.DataFrame({"time": t, "setpoint": r, "pv": ym, "output": u}).to_csv(index=False), "sample_loop.csv")
        upl = st.file_uploader("Upload CSV", type="csv", key="loop_up")
    if upl is None:
        note("Upload a CSV with time, setpoint (optional), process variable and controller output columns. The sample file shows the format.")
        return
    upl.seek(0)
    df = pd.read_csv(upl).select_dtypes("number")
    cols = list(df.columns)
    with card():
        c = st.columns(4)
        tc = c[0].selectbox("Time column", cols, index=0)
        pc = c[1].selectbox("Process variable", cols, index=min(2, len(cols) - 1))
        sc = c[2].selectbox("Setpoint column", ["(none: I will define the step)"] + cols, index=2 if len(cols) > 2 else 0)
        uc = c[3].selectbox("Controller output", ["(none)"] + cols)
    tu_, yu_ = df[tc].to_numpy(float), df[pc].to_numpy(float)
    if sc.startswith("("):
        with card():
            c = st.columns(2)
            ts_in = c[0].number_input("Step time (s)", value=float(tu_[0]))
            sv_in = c[1].number_input("New setpoint value", value=float(yu_[-1]))
        ru_ = np.where(tu_ >= ts_in, sv_in, yu_[0])
    else:
        ru_ = df[sc].to_numpy(float)
    mu = step_metrics(tu_, smooth(yu_, sm), ru_, band)
    if mu is None:
        st.error("No clear step detected in this data.")
        return
    for col, (lab, val, ok, sub) in zip(st.columns(4), [
            ("Overshoot", fmt(mu["os"], " %", 1), mu["os"] <= specs["os"], f"Limit {specs['os']:g} %"),
            ("Rise time", fmt(mu["tr"], " s"), (not np.isnan(mu["tr"])) and mu["tr"] <= specs["tr"], f"Limit {specs['tr']:g} s"),
            ("Settling time", fmt(mu["ts"], " s") if not np.isnan(mu["ts"]) else "Not settled",
             (not np.isnan(mu["ts"])) and mu["ts"] <= specs["ts"], f"Limit {specs['ts']:g} s"),
            ("Steady-state error", fmt(mu["sse"], " %"), mu["sse"] <= specs["sse"], f"Limit {specs['sse']:g} %")]):
        with col, card():
            st.markdown(stat(lab, val, "Pass" if ok else "Fail", ok, sub), unsafe_allow_html=True)
    extra, msg = None, None
    try:
        (wn, z), tf_, yf_ = fit_second_order(*mu["seg"])
        mk = mu["mk"]
        extra = (mk["t0"] + tf_, mk["y0"] + mk["A"] * yf_, "Fitted 2nd-order model")
        pos = 100 * np.exp(-np.pi * z / np.sqrt(1 - z * z)) if z < 1 else 0
        msg = f"Model identification: ωn ≈ {wn:.2f} rad/s, ζ ≈ {z:.2f}, predicted overshoot {pos:.1f} %."
    except Exception:
        msg = "The second-order model fit failed for this data."
    L, R = st.columns([2.3, 1])
    with L, card():
        title("Response")
        uo = df[uc].to_numpy(float) if uc != "(none)" else None
        show(response_fig(tu_, ru_, smooth(yu_, sm), uo, mu, band, extra=extra))
    with R:
        with card():
            title("Loop health")
            st.markdown(gauge_svg(score(mu, specs)), unsafe_allow_html=True)
        with card():
            title("Diagnosis")
            st.markdown("".join(f'<div class="tip">{x}</div>' for x in diagnose(mu, specs, 0.0)) +
                        f'<div class="tip">{msg}</div>', unsafe_allow_html=True)


# ============================ 14. PAGE: THEORY ============================
def mini_diagram(kind_):
    wn_, z_ = 3.0, 0.35
    tt = np.linspace(0, 6, 500)
    y_ = signal.step(([wn_ ** 2], [1, 2 * z_ * wn_, wn_ ** 2]), T=tt)[1]
    fig = go.Figure()
    ann = lambda x_, y2, txt, pos="top": fig.add_annotation(x=x_, y=y2, text=txt, showarrow=False,
                                                             font=dict(color="#fafafa", size=11), yshift=12 if pos == "top" else -12)
    ipk = int(np.argmax(y_))
    if kind_ == "sse":
        y_ = 0.85 * (1 - np.exp(-tt / 0.8))
    if kind_ != "zeta":
        fig.add_trace(go.Scatter(x=tt, y=y_, line=dict(color="#fafafa", width=2.2), showlegend=False))
        fig.add_hline(y=1, line=dict(color="#71717a", dash="dash", width=1))
    if kind_ == "os":
        fig.add_trace(go.Scatter(x=[tt[ipk]] * 2, y=[1, y_[ipk]], mode="lines+markers", line=dict(color="#c4c7d2", width=3),
                                 marker=dict(size=[0, 8]), showlegend=False))
        ann(tt[ipk] + 1.0, (1 + y_[ipk]) / 2, "overshoot")
    elif kind_ == "tr":
        t10, t90 = cross_time(tt, y_, .1), cross_time(tt, y_, .9)
        fig.add_vrect(x0=t10, x1=t90, fillcolor="#c4c7d2", opacity=.18, line_width=0)
        fig.add_hline(y=.1, line=dict(color="#52525b", dash="dot", width=1))
        fig.add_hline(y=.9, line=dict(color="#52525b", dash="dot", width=1))
        ann((t10 + t90) / 2, 1.28, "rise time")
    elif kind_ == "tp":
        fig.add_vline(x=tt[ipk], line=dict(color="#c4c7d2", width=2))
        ann(tt[ipk] + 0.9, 0.5, "peak time")
    elif kind_ == "ts":
        fig.add_hrect(y0=.98, y1=1.02, fillcolor="#c4c7d2", opacity=.18, line_width=0)
        outs = np.where(np.abs(y_ - 1) > .02)[0]
        tset = tt[outs[-1] + 1]
        fig.add_vline(x=tset, line=dict(color="#c4c7d2", width=2))
        ann(tset + 0.9, 0.5, "settling time")
    elif kind_ == "sse":
        fig.add_trace(go.Scatter(x=[5.5, 5.5], y=[0.85, 1], mode="lines", line=dict(color="#c4c7d2", width=3), showlegend=False))
        ann(4.6, 0.92, "error")
    else:
        for zz, c_ in zip([0.2, 0.5, 1.0, 2.0], ["#52525b", "#a1a1aa", "#fafafa", "#71717a"]):
            fig.add_trace(go.Scatter(x=tt * 1.5, y=signal.step(([1], [1, 2 * zz, 1]), T=tt * 1.5)[1],
                                     name=f"ζ={zz}", line=dict(color=c_, width=1.8)))
    dark(fig, 190).update_layout(margin=dict(l=2, r=2, t=6, b=2), showlegend=kind_ == "zeta",
                                 legend=dict(orientation="h", y=-0.05, font=dict(size=10)))
    fig.update_xaxes(showticklabels=False, showgrid=False)
    fig.update_yaxes(showticklabels=False, showgrid=False)
    return fig


def page_theory():
    head("Theory", "What each measurement means, shown on a typical underdamped step response.")
    items = [
        ("os", "Overshoot", "How far the output jumps past its final value. Too much can damage equipment or trip alarms.",
         r"\%OS=\frac{y_{peak}-y_{final}}{y_{final}-y_{0}}\times100"),
        ("tr", "Rise time", "How fast the output climbs from 10 % to 90 % of its final value.", r"t_r=t_{90\%}-t_{10\%}"),
        ("tp", "Peak time", "The moment the output reaches its highest point.", r"t_p=\frac{\pi}{\omega_n\sqrt{1-\zeta^{2}}}"),
        ("ts", "Settling time", "How long until the output stays inside a ±2 % band around the final value.",
         r"t_s\approx\frac{4}{\zeta\,\omega_n}"),
        ("sse", "Steady-state error", "How far the final value ends up from the target once everything has settled.",
         r"e_{ss}=r-y_{final}"),
        ("zeta", "Damping ratio ζ", "How quickly oscillations die out. Low ζ rings, high ζ is sluggish. About 0.7 is the usual design target.",
         r"\zeta=\frac{-\ln(\%OS/100)}{\sqrt{\pi^{2}+\ln^{2}(\%OS/100)}}"),
    ]
    for row in (items[:3], items[3:]):
        for col, (k_, name_, txt, latex) in zip(st.columns(3), row):
            with col, card():
                title(name_, txt)
                show(mini_diagram(k_))
                st.latex(latex)
    with card():
        title("Try it yourself", "Move the sliders and watch the metrics follow the formulas.")
        c1, c2 = st.columns([1, 2.4])
        with c1:
            zz = st.slider("Damping ratio ζ", 0.05, 2.0, 0.4, 0.05, key="th_z")
            ww = st.slider("Natural frequency ωn (rad/s)", 0.5, 10.0, 3.0, 0.5, key="th_w")
        n_, d_ = [ww ** 2], [1, 2 * zz * ww, ww ** 2]
        T_ = 6 / np.min(-np.roots(d_).real)
        tt = np.linspace(0, T_, 800)
        y_ = signal.step((n_, d_), T=tt)[1]
        mm = step_metrics(*padded_step(tt, y_), 0.02)
        with c1:
            st.markdown(kv([("Overshoot", fmt(mm["os"], " %", 1)), ("Rise time", fmt(mm["tr"], " s")),
                            ("Peak time", fmt(mm["tp"], " s")), ("Settling time (2 %)", fmt(mm["ts"], " s"))]), unsafe_allow_html=True)
        with c2:
            fig = go.Figure(go.Scatter(x=tt, y=y_, line=dict(color="#fafafa", width=2.4), showlegend=False))
            fig.add_hline(y=1, line=dict(color="#71717a", dash="dash"))
            fig.add_hrect(y0=.98, y1=1.02, fillcolor="white", opacity=.07, line_width=0)
            show(dark(fig, 300).update_layout(xaxis_title="Time (s)", yaxis_title="Output"))
    terms = [("Accuracy", "How close a reading is to the true value."),
             ("Precision", "How closely repeated readings agree with each other, whether or not they are correct."),
             ("Range and span", "Range is the lowest to highest value the instrument can measure. Span is the difference between them."),
             ("Sensitivity", "Change in output for a unit change in input: the slope of the calibration line."),
             ("Linearity", "How closely the output follows a straight line against the input."),
             ("Hysteresis", "The output differs for the same input depending on whether the input is rising or falling."),
             ("Dead zone", "A range of input around zero where the output does not respond."),
             ("Resolution", "The smallest change in input the instrument can show."),
             ("Repeatability", "Agreement between readings of the same input under the same conditions."),
             ("Speed of response", "How quickly the output follows a change in input. Often given as a time constant."),
             ("Fidelity", "How faithfully the output reproduces a changing input without distortion."),
             ("Dynamic error", "The difference between the true input and the output while the input is changing.")]
    with card():
        title("Glossary")
        st.markdown('<div class="gl">' + "".join(f'<div class="term"><b>{a}</b><p>{b}</p></div>' for a, b in terms) + "</div>",
                    unsafe_allow_html=True)


# ============================ 15. ROUTER ============================
{"Overview": page_overview, "Tuning Lab": page_tuning, "Robustness": page_robust, "Sensor Dynamics": page_sensor,
 "Static Characteristics": page_static, "Lab Validation": page_lab, "Your Data": page_data,
 "Theory": page_theory}[st.session_state.page]()
