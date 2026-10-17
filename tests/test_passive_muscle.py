import numpy as np
from scipy.integrate import solve_ivp

import functions
import graded_metrics as gm
import network
import segment
import settings


def setup_function():
    settings.reset_defaults()
    segment.configure()


def _legacy_rhs(state, current):
    """Independent copy of the pre-existing reduced segment equation (no passive option)."""
    n = segment.N_CELLS
    v, w = state[:n], state[n:]
    s = 1.0 / (1.0 + np.exp(-settings.k_syn * (v - settings.V_th)))
    exc = settings.G_syne * (segment.E_CONN @ s) * (v - settings.E_syne)
    inh = settings.G_syni * (segment.I_CONN @ s) * (v - settings.E_syni)
    gap = settings.G_gap * (segment.GJ_CONN * (v[:, None] - v[None, :])).sum(axis=1)
    dv = (settings.g * functions.f_vec(v) - w - exc - inh - gap + current) / settings.C
    dw = (functions.w_inf_vec(v) - w) / settings.tau_w
    return np.concatenate([dv, dw])


def test_default_behaviour_unchanged_rhs_and_trajectory():
    current = segment.drive_along("AVA", 3.0)
    rng = np.random.default_rng(0)
    for _ in range(5):
        state = np.concatenate([rng.uniform(-75, -30, 17), rng.uniform(0, 20, 17)])
        legacy = _legacy_rhs(state, current)
        np.testing.assert_array_equal(segment.rhs_vw(state, current), legacy)
        np.testing.assert_array_equal(segment.rhs_vw(state, current, passive_indices=None), legacy)
        np.testing.assert_array_equal(segment.rhs_vw(state, current, passive_indices=()), legacy)
    args = dict(t_span=(0, 4000), y0=segment.reduced_rest_state(), method="BDF", rtol=1e-6, atol=1e-8)
    new = solve_ivp(lambda t, x: segment.rhs_vw(x, current), **args)
    old = solve_ivp(lambda t, x: _legacy_rhs(x, current), **args)
    np.testing.assert_array_equal(new.y, old.y)
    assert np.ptp(new.y[3]) > 20  # the canonical AVA segment is actually oscillating


def test_passive_leak_matches_homotopy_definition():
    assert functions.passive_leak_conductance() == settings.g * settings.m1
    v = np.array([-80.0, -70.0, -60.0])
    np.testing.assert_allclose(settings.g * functions.f_leak(v),
                               functions.passive_leak_conductance() * (settings.L - v))


def test_passive_muscle_at_rest_stays_and_relaxes_to_leak_reversal():
    muscles = list(segment.muscle_indices())
    neurons = [i for i in range(segment.N_CELLS) if i not in muscles]
    zero = np.zeros(segment.N_CELLS)
    rhs = lambda x: segment.rhs_vw(x, zero, ablated_indices=neurons, passive_indices=muscles)
    rest = segment.reduced_rest_state()
    assert np.all(rhs(rest)[muscles] == 0.0)  # zero input: exact rest
    # displaced start relaxes exponentially with tau = C / g_leak
    start = rest.copy()
    start[muscles] = -50.0
    sol = solve_ivp(lambda t, x: rhs(x), (0, 60.0), start, method="BDF", rtol=1e-10, atol=1e-12,
                    t_eval=[10.0, 60.0])
    tau = settings.C / functions.passive_leak_conductance()
    expected = settings.L + 20.0 * np.exp(-np.array([10.0, 60.0]) / tau)
    np.testing.assert_allclose(sol.y[muscles[0]], expected, rtol=1e-6)
    assert abs(sol.y[muscles[0], -1] - settings.L) < 0.1


def test_passive_muscle_has_no_recovery_or_bistable_dynamics():
    current = segment.drive_along("AVA", 3.0)
    muscles = list(segment.muscle_indices())
    state = segment.reduced_rest_state()
    state[muscles] = -30.0  # deep in the plateau/upper branch
    a = state.copy()
    b = state.copy()
    b[segment.N_CELLS + np.array(muscles)] = 25.0  # arbitrary w must not matter
    da = segment.rhs_vw(a, current, passive_indices=muscles)
    db = segment.rhs_vw(b, current, passive_indices=muscles)
    assert np.all(da[segment.N_CELLS:][muscles] == 0.0)
    np.testing.assert_array_equal(da[muscles], db[muscles])
    # voltage derivative is leak + synaptic only (no g f(V))
    latching = segment.rhs_vw(a, current)
    assert not np.allclose(da[muscles], latching[muscles])
    # neurons are unaffected because muscles send nothing back
    neurons = [i for i in range(segment.N_CELLS) if i not in muscles]
    np.testing.assert_array_equal(da[neurons], latching[neurons])
    dw_neurons = segment.N_CELLS + np.array(neurons)
    np.testing.assert_array_equal(da[dw_neurons], latching[dw_neurons])


def test_network_passive_option_default_unchanged_and_leak_only():
    network.configure()
    n = network.N_CELLS
    current = network.drive_vector(IAVB=2.5)
    state = network.reduced_rest_state()
    state[:n] = np.linspace(-72, -30, n)
    muscles = network.muscle_indices()
    base = network.rhs_vw(state, current)
    np.testing.assert_array_equal(network.rhs_vw(state, current, passive_indices=None), base)
    passive = network.rhs_vw(state, current, passive_indices=muscles)
    assert np.all(passive[n:][muscles] == 0.0)
    neurons = np.setdiff1d(np.arange(n), muscles)
    np.testing.assert_array_equal(passive[:n][neurons], base[:n][neurons])
    # one muscle: dV*C = g_leak (L-V) - syn - gap + I
    i = muscles[0]
    assert passive[i] != base[i]


# ---- graded metrics --------------------------------------------------------------------


def _wave(freq=0.8, amp=5.0, phase=0.0, mean=-65.0, seconds=15.0, dt=5.0):
    t = np.arange(0.0, seconds * 1000.0, dt)
    return t, mean + amp * np.cos(2 * np.pi * freq * t / 1000.0 + 2 * np.pi * phase)


def test_fundamental_frequency_and_amplitude():
    t, x = _wave(freq=0.77, amp=4.0)
    assert abs(gm.fundamental_frequency(t, x) - 0.77) < 0.005
    sw = gm.swing_metrics(t, x, 0.77)
    assert abs(sw["fundamental_pp_mv"] - 8.0) < 0.2
    assert sw["fundamental_fraction"] > 0.99


def test_flat_trace_gives_nan_frequency_and_phase():
    t, _ = _wave()
    flat = np.full(t.size, -70.0)
    assert np.isnan(gm.fundamental_frequency(t, flat))
    _, x = _wave()
    assert np.isnan(gm.dv_phase(t, x, flat, 0.8)[0])


def test_dv_phase_antiphase_inphase_and_signed():
    t, a = _wave()
    _, b = _wave(phase=0.5)
    assert abs(gm.dv_phase(t, a, b, 0.8)[0] - 0.5) < 0.01
    assert gm.dv_phase(t, a, a, 0.8)[0] < 0.01
    _, c = _wave(phase=-0.2)  # c peaks 0.2 cycle after a
    folded, signed = gm.dv_phase(t, a, c, 0.8)
    assert abs(folded - 0.2) < 0.01 and abs(abs(signed) - 0.2) < 0.01


def test_cell_phase_lags_and_activation_ratio():
    t, ref = _wave()
    _, late = _wave(phase=-0.3)
    lag = gm.cell_phase_lags(t, np.vstack([ref, late]), 0.8, ref)
    assert abs(lag[0]) < 0.01 or abs(lag[0] - 1) < 0.01
    assert abs(lag[1] - 0.3) < 0.01
    assert gm.activation_ratio(2.0, 8.0) == 0.25
    assert gm.is_active(2.0, 8.0) and not gm.is_active(1.9, 8.0)
    assert gm.recruitment_index([1.5, 0.5]) == 0.75


def test_segment_phase_profile_recovers_lag_and_direction():
    t, _ = _wave()
    lag_cycles = 0.04  # each segment 0.04 cycle later -> anterior-to-posterior
    traces = np.array([_wave(phase=-k * lag_cycles)[1] for k in range(6)])
    prof = gm.segment_phase_profile(t, traces)
    assert prof["direction"] == "anterior-to-posterior"
    assert abs(prof["span_cycles"] - 5 * lag_cycles) < 0.005
    assert prof["linearity_r2"] > 0.999
    assert abs(prof["slope_ms_per_segment"] - lag_cycles * 1000 / 0.8) < 1.0
    rev = gm.segment_phase_profile(t, traces[::-1])
    assert rev["direction"] == "posterior-to-anterior"


def test_graded_summary_reads_activation_from_dv_signal():
    # 8 dorsal and 9 ventral muscle classes (3 each); D-V swing adds in antiphase, cancels in phase.
    classes = np.array([1] + [8] * 3 + [9] * 3)
    t, neuron = _wave(amp=20.0)
    _, d = _wave(amp=4.0)
    _, v_anti = _wave(amp=4.0, phase=0.5)
    anti = gm.graded_segment_summary(t, np.vstack([neuron] + [d] * 3 + [v_anti] * 3), classes)
    assert abs(anti["dv_fundamental_pp_mv"] - 48.0) < 1.2
    inphase = gm.graded_segment_summary(t, np.vstack([neuron] + [d] * 6), classes, control=anti)
    assert inphase["dv_fundamental_pp_mv"] < 0.1
    assert inphase["dv_activation_ratio"] < 0.01
    assert abs(inphase["dorsal_fundamental_pp_mv"] - 24.0) < 0.6  # per-side swing = sum of 3 muscles
    assert abs(inphase["frequency_hz"] - 0.8) < 0.005  # frequency from the sides, not the cancelled D-V
