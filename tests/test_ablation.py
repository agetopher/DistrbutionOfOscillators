"""Cell ablation (Params.ablate): clamped cells stay put and drive no one; the empty default is the plain model (fast)."""

import numpy as np

import model


def test_ablation_clamps_and_cuts_coupling():
    p = model.Params(ablate="DB+17")  # class DB (every segment) and cell 17
    cells = model.ablated_cells(p.ablate)
    assert set(cells) == set(np.flatnonzero(model.CLASSES == 3)) | {17}
    s = model.System(p, "AVB")
    x = s.initial_state("rand", 3)
    f = s.rhs(0.0, x)
    assert np.all(x[cells] == model.L) and np.all(x[model.N + cells] == 0)  # starts at rest even from a rand IC
    assert np.all(f[cells] == 0) and np.all(f[model.N + cells] == 0)  # and stays there
    x2 = x.copy()
    x2[cells] = -35.0  # moving an ablated cell changes nobody else's derivative
    assert np.array_equal(np.delete(s.rhs(0.0, x2), cells), np.delete(f, cells))
    J = s.jac(0.0, x).toarray()
    assert np.all(J[cells] == 0)
    h, num = 1e-6, np.zeros_like(J)
    for k in range(J.shape[0]):
        d = np.zeros(J.shape[0])
        d[k] = h
        num[:, k] = (s.rhs(0, x + d) - s.rhs(0, x - d)) / (2 * h)
    assert np.allclose(J, num, atol=1e-5)


def test_empty_ablation_is_the_default():
    a, b = model.System(model.Params(), "AVA"), model.System(model.Params(ablate=()), "AVA")
    x = a.initial_state("rand", 1)
    assert np.array_equal(a.rhs(0, x), b.rhs(0, x)) and (a.jac(0, x) != b.jac(0, x)).nnz == 0
    assert model.Params(ablate="none").ablate == () and model.params_from_dict({"p_ablate": "AS+3"}).ablate == ("AS", 3)
    assert model.Params(ablate=("ZZ", 999)).problems()
