"""与 rswfn 对齐后新增/补齐接口的测试。

覆盖：utils、maths、datas、editor、base、props、reader、rsxcs、qmcal 新接口。
只做轻量计算，不跑 SCF。
"""

from pathlib import Path

import numpy as np
import pytest

import pywfn
from pywfn import _core
from pywfn.base import Atoms, Mole, Vec3

root = Path(__file__).parent.parent


def test_version():
    assert isinstance(pywfn.rswfn_version(), str)
    assert pywfn.rswfn_version() == _core.utils.rswfn_version()
    assert pywfn.rswfn_version() == "0.6.1"


def test_utils():
    from pywfn import utils

    assert utils.file_name(r"E:\a\b.txt") == "b"
    assert utils.file_type(r"E:\a\b.txt") == "txt"
    assert utils.fort_form(1.23456, 3) == "1.235E+00"
    assert utils.all_same([1.0, 2.0], [1.0, 2.0]) is True
    assert utils.all_same([1.0, 2.0], [1.0, 3.0]) is False

    mat = np.array([[1.0, 2.0], [2.0, 4.0]])
    assert utils.symm_matrix(mat) is True
    assert utils.posi_matrix(np.eye(2)) is True
    assert utils.posi_matrix(np.array([[1.0, 2.0], [2.0, -1.0]])) is False
    assert utils.has_nan(mat) is False
    assert utils.same_matrix(mat, mat.copy()) is True
    utils.show_matrix(mat)
    utils.comp_matrix(mat, mat.copy(), 1)


def test_maths_basic():
    from pywfn import maths

    assert maths.arg_max([1.0, 5.0, 3.0]) == (1, 5.0)
    assert maths.arg_min([1.0, 5.0, 3.0]) == (0, 1.0)
    assert np.allclose(maths.vec_cross([1, 0, 0], [0, 1, 0]), [0, 0, 1])
    assert np.isclose(maths.vec_len([3, 4, 0]), 5.0)
    assert np.isclose(maths.vec_dist([0, 0, 0], [3, 4, 0]), 5.0)
    assert np.allclose(maths.vec_norm([3, 4, 0]), [0.6, 0.8, 0])
    assert isinstance(maths.vec_psd([1, 2, 2]), float)
    assert np.isclose(maths.calc_dist([0, 0, 0], [3, 4, 0]), 5.0)
    assert np.allclose(maths.vec_project([1, 1, 0], [1, 0, 0]), [1, 0, 0])
    assert maths.sign(2.0, -1.0) == -2.0

    mat = np.array([[2.0, 0.0], [0.0, 4.0]])
    assert np.isclose(maths.det(mat), 8.0)
    assert np.allclose(maths.inv(mat), [[0.5, 0], [0, 0.25]])
    vals, vecs = maths.eigh(mat)
    assert np.allclose(sorted(vals), [2.0, 4.0])

    plan = maths.get_plan_by_3points(Vec3.new(0, 0, 0), Vec3.new(1, 0, 0), Vec3.new(0, 1, 0))
    assert np.allclose(plan[:3], [0, 0, 1])
    assert np.isclose(plan[3], 0.0)

    prob = maths.bolzman_dist([0.0, 1.0], 300.0)
    assert np.isclose(sum(prob), 1.0)


def test_datas():
    from pywfn import datas
    from pywfn.datas import btrans, consts, dhmo2, integ, rdens, roots, rys_root, temps

    assert np.isclose(consts.BOHR, 1.8897261254578281)
    assert integ.RHM.shape == integ.WHM.shape
    assert consts.BOHR > 0
    assert len(datas.FACS) == 6
    assert isinstance(temps.GJF, str) and len(temps.GJF) > 0

    assert len(roots.hermite(3)) == 3
    assert len(roots.legendre(3)) == 3
    assert len(roots.rys_roots(3, 0.5)) == 3
    assert len(roots.RYS_ROOTS_1) == 1
    assert len(roots.RYS_ALPS) == 50

    r1, w1 = rys_root.rys_root1(0.5)
    assert len(r1) == len(w1) == 1
    assert len(rys_root.rys_roots(4, 0.5)) == 4
    assert len(rys_root.POLY_LARGEX_RT) == 496

    assert len(dhmo2.get_paras(6, 6, 2, 2)) == 59
    assert rdens.get_rad_dens_v1(6, 0.5) >= 0

    assert btrans.lmn2sym([1, 0, 0]) == "PX"
    assert btrans.sym2lmn("PX") == [1, 0, 0]
    assert btrans.sym2ang("PX") == 1
    assert btrans.sym2stp("S") == 0
    assert len(btrans.ang2lmns(2)) == 6
    assert len(btrans.ang2syms(2, "car")) == 6
    assert btrans.get_sph_syms() == btrans.get_sph_syms_no_cache()
    assert len(btrans.len2syms(1)) == 1
    assert btrans.DMAT_T.shape == btrans.DMAT.T.shape
    assert btrans.FMAT_T.shape == btrans.FMAT.T.shape
    assert btrans.PMAT.shape == (3, 3)
    assert btrans.PMAT_T.shape == (3, 3)
    assert btrans.SMAT.shape == (1, 1)
    assert btrans.SMAT_T.shape == (1, 1)

    from pywfn.datas import lebedev

    assert len(lebedev.NSPH) == 32
    assert lebedev.NSPH[:3] == [6, 14, 26]
    assert lebedev.nsph2lsph(302) == 13
    assert lebedev.cut_lsph(1.0, 10) <= 10
    lg, lw = lebedev.sph_grids(lebedev.nsph2lsph(14))
    assert len(lg) == len(lw) == 14

    from pywfn.datas import elems

    assert elems.atm2sym_no_cache(6) == "C"
    assert elems.get_by_idx_no_cache(6).sym == "C"
    assert np.isclose(elems.zeff_no_cache(6, 1), elems.zeff(6, 1))


def test_editor():
    from pywfn import editor

    pts = np.array([[1.0, 0.0, 0.0]])
    res = editor.rotate_points(pts, [0, 0, 0], [0, 0, 1], np.pi / 2)
    assert np.isclose(np.linalg.norm(res[0]), 1.0)
    assert np.isclose(res[0][2], 0.0)
    assert np.allclose(np.abs(res[0][:2]), [0.0, 1.0], atol=1e-8)


def test_base_extras():
    from pywfn.base import Ato, Bas

    ato = Ato(_core.base.Ato(0, 0, 1, "PX", 0, "sph", [1.0], [1.0]))
    assert ato.ang == 1
    assert ato.lmn() == [1, 0, 0]
    bas = Bas(_core.base.Bas(0, 0, 1, 1.0, 1.0))
    assert bas.alp == 1.0

    atoms = _core.base.Atoms([6, 1], [[0, 0, 0], [1, 0, 0]], [0.0, 0.0])
    assert atoms.len() == 2
    assert np.isclose(atoms.dmat()[0, 1], 1.0)
    assert np.isclose(atoms.cent([0, 1]).x, 0.5)
    assert len(atoms.idxs()) == 2
    assert atoms.nuc_eng() > 0.0

    mole = Mole.from_file(f"{root}/moles/C6H6.fch")
    assert mole.formula() != ""
    assert mole.ncrg() > 0
    assert len(mole.rings()) >= 1
    assert mole.equal(mole.clone()) is True


def test_props_extras():
    from pywfn.props.atomprop import charge
    from pywfn.props.bondprop import order
    from pywfn.props.gridprop import GridVals, dftgrid
    from pywfn.props.orbtprop import mocv

    gv = GridVals(1.0, [0.0, 1.0, 0.0], [[0.0] * 3] * 3)
    assert gv.val0 == 1.0
    assert np.allclose(gv.val1, [0.0, 1.0, 0.0])
    assert len(gv.val2s()) == 9

    mole = Mole.from_file(f"{root}/moles/C6H6.fch")
    caler = dftgrid.Calculator(mole)
    grids, weits, radii = caler.atm_grids(0, 10, 14)
    assert grids.shape[0] == len(weits) == len(radii)
    mgrids, mweits, matms, mradii = caler.mol_grids(10, 14)
    assert mgrids.shape[0] == len(mweits) == len(matms) == len(mradii)

    dmat = mole.get_dmat("sph")
    smat = mole.get_smat("sph")
    omat = order.order(dmat, smat, "mayer")
    assert omat.shape == dmat.shape
    uplo = mole.basis.shls.atm_uplo("sph")
    eles = charge.qmat2eles(dmat, uplo)
    assert len(eles) == mole.atoms.len()

    assert mocv.OrderDType.PI != mocv.OrderDType.SI
    dest = mocv.MocvDest.OrderDecom(mocv.OrderDType.PI)
    assert isinstance(mocv.mocv_atos(mole, dest), list)


def test_resp():
    from pywfn.props.atomprop import resp

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    caler = resp.Calculator(mole)
    res = caler.resp()
    assert len(res.charges) == mole.atoms.len()
    assert res.n_points > 0
    assert np.all(np.isfinite(res.charges))
    assert abs(res.charges.sum()) < 0.5

    opts = resp.RespOptions.default()
    assert opts.pt_density > 0
    res2 = caler.resp_with(opts)
    assert np.allclose(res2.charges, res.charges, atol=1e-5)

    pts = caler.mk_points(opts)
    assert pts.shape[1] == 3
    vals = caler.esp_values(pts[:5])
    assert vals.shape == (5,)


def test_reader_extras():
    from pywfn.reader import FileType, charge_number, get_fileType, read_lines

    assert get_fileType(r"E:\a\b.fchk") == FileType.Fch
    assert get_fileType(r"E:\a\b.out") == FileType.Log
    assert charge_number(0, 1, 16) == (8, 8)
    lines = read_lines(f"{root}/moles/C6H6.fch")
    assert len(lines) > 5

    mole = Mole.from_file(f"{root}/moles/C6H6.fch")
    assert mole.charge == 0


def test_rsxcs():
    from pywfn import rsxcs

    names = rsxcs.supported_names()
    assert "B3LYP" in names
    assert "HF" not in names
    func = _core.rsxcs.XcFunc.from_name("b3lyp")
    assert func is not None
    assert len(rsxcs.supported()) > 0
    hf = _core.rsxcs.XcFunc.from_name("hf")
    assert hf is not None and hf.is_hf()
    assert rsxcs.XcFunc.is_hf(hf) is True
    assert isinstance(rsxcs.XcFunc.describe(func), str)
    assert rsxcs.XcFunc.name(func) == "B3LYP"
    assert np.allclose(rsxcs.XcFunc.exchange_weights(func), (0.2, 0.0))
    assert _core.rsxcs.XcFunc.from_name("lda_x") is None

    infos = rsxcs.func_infos()
    assert len(infos) == len(rsxcs.supported())
    assert infos[0].name == names[0]

    wb = _core.rsxcs.XcFunc.from_name("wb97xd")
    assert wb is not None and wb.is_range_separated()
    assert wb.range_separation_omega() is not None
    assert _core.rsxcs.XcFunc.from_name("m06l") is not None


def test_rsxcs_040():
    from pywfn import rsxcs

    b3 = rsxcs.XcFunc.from_name("b3lyp")
    assert b3 is not None and b3.is_hybrid()
    assert rsxcs.XcFunc.needs_tau(b3) is False
    m06 = rsxcs.XcFunc.from_name("m06l")
    assert m06 is not None and rsxcs.XcFunc.needs_tau(m06) is True
    wb = rsxcs.XcFunc.from_name("wb97xd")
    assert wb is not None and rsxcs.XcFunc.is_range_separated(wb) is True
    assert rsxcs.XcFunc.range_separation_omega(wb) is not None

    infos = {info.name: info for info in rsxcs.func_infos()}
    assert infos["M06-L"].needs_tau is True
    assert infos["wB97XD"].range_separated is True

    ev = rsxcs.RsXcs(rsxcs.XcFunc.B3LYP)
    out = ev.run([0.1, 0.2], [0.01, 0.02])
    assert len(out) == 4 and len(out[3]) == 0
    out_m = rsxcs.RsXcs(rsxcs.XcFunc.M06L).run([0.1], [0.01], [0.5])
    assert len(out_m) == 4 and len(out_m[3]) == 1
    spin = ev.run_spin([0.05], [0.05], [0.001], [0.001], [0.001])
    assert len(spin) == 8 and len(spin[6]) == 0 and len(spin[7]) == 0


def test_engine_and_ks_040():
    from pywfn.qmcal import ks
    from pywfn.rsint import Engine

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    eng = Engine.new_with_omega(mole, 1e-11, 64 * 1024 * 1024, 0.2)
    assert eng.nato() > 0

    dmat = np.eye(2)
    hmat = np.diag([1.0, 2.0])
    jmat = np.zeros((2, 2))
    kex = np.diag([0.1, 0.2])
    e = ks.rks_ele_eng_kex(dmat, hmat, jmat, kex, 0.5)
    assert np.isclose(e, 3.0 - 0.25 * 0.3 + 0.5)
    ek = ks.uks_ele_eng_kex(
        dmat, hmat, jmat, dmat, np.zeros((2, 2)), kex, np.zeros((2, 2)), 0.5
    )
    assert np.isclose(ek, 3.0 - 0.5 * 0.3 + 0.5)


def test_bond_interaction_open_shell_050():
    from pywfn.props.bondprop import energy as bond_energy

    mole = Mole.from_file(f"{root}/moles/C6H6_N.fch")
    cal = bond_energy.Calculator.with_func(mole, "b3lyp")
    res = cal.bond_interaction_energy(0, 1)
    energy = res.total()
    assert np.isfinite(energy)
    decom = cal.bond_interaction_energy_decom(0, 1)
    assert np.isclose(decom.energy.total(), energy, atol=1e-6)
    assert abs(decom.closure_error()) < 1e-6


def test_bond_interaction_becke_061():
    from pywfn.props.bondprop import energy as bond_energy

    mole = Mole.from_file(f"{root}/moles/C6H6_N.fch")
    cal = bond_energy.Calculator.with_func(mole, "b3lyp")
    res = cal.bond_interaction_energy_becke_with_grid(0, 1, 24, 110)
    energy = res.total()
    assert np.isfinite(energy)
    decom = cal.bond_interaction_energy_becke_decom_with_grid(0, 1, 24, 110)
    assert np.isclose(decom.energy.total(), energy, atol=1e-6)
    assert abs(decom.closure_error()) < 1e-6


def test_march():
    from pywfn.maths import march

    n = 5
    shape = [n, n, n]
    xs = np.linspace(-1, 1, n)
    grids = np.array([[x, y, z] for x in xs for y in xs for z in xs])
    values = (grids**2).sum(axis=1)
    verts, types = march.march_cube_v1(shape, grids, values, 0.5)
    assert len(verts) == len(types)
    verts2, types2 = march.surface_nets_v1(shape, grids, values, 0.5)
    assert len(verts2) == len(types2)


def test_base_030():
    from pywfn.base import Ato, Basis

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    basis = Basis.from_name("STO-3G", mole.atoms, "sph")
    assert basis.nbas() > 0
    assert basis.nshl() > 0

    ato = Ato(_core.base.Ato(0, 0, 0, "S", 0, "sph", [1.0], [1.0]))
    assert ato.effrad(1e-6) > 0

    mask = mole.core_p_shell_mask()
    assert isinstance(mask, list)
    assert all(isinstance(flag, bool) for flag in mask)


def test_rsbse_030(monkeypatch, tmp_path):
    from pywfn import rsbse

    target = tmp_path / "basis"
    monkeypatch.setenv("RSWFN_BASIS_DIR", str(target))
    assert rsbse.BASIS_EXT == "txt"
    assert "STO-3G" in rsbse.builtin_names()
    assert Path(rsbse.basis_dir()) == target

    entries = rsbse.basis_entries()
    assert any(entry.name == "STO-3G" and entry.builtin for entry in entries)
    assert rsbse.init() == target


def test_guess_030():
    from pywfn.qmcal import guess

    assert guess.Guess.from_name("sad").name() == "sad"
    assert guess.Guess.from_name("hcore").name() == "hcore"
    assert guess.Guess.from_name("unknown") is None

    identity = np.eye(2)
    hmat = np.array([[1.0, 0.0], [0.0, 2.0]])
    assert np.allclose(guess.hcore_cmat(identity, hmat), identity)
    expected = np.array([[2.0, 0.0], [0.0, 0.0]])
    assert np.allclose(guess.hcore_dmat(identity, hmat, 2), expected)
    assert np.allclose(
        guess.Guess.Hcore.dmat(identity, hmat, [0, 1], [1, 1], 2), expected
    )
    da, db = guess.Guess.Hcore.udmat(identity, hmat, [0, 1], [1, 1], 2, 1)
    assert da.shape == db.shape == (2, 2)


def test_hf_030():
    from pywfn.qmcal import guess, hf

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    rhf = hf.RHF(mole)
    assert rhf.guess.name() == "sad"
    rhf.guess = guess.Guess.Hcore
    assert rhf.guess.name() == "hcore"
    assert rhf.max_iter > 0
    assert rhf.tol > 0
    assert rhf.max_mem > 0

    expected = np.array([[2.0, 0.0], [0.0, 0.0]])
    assert np.allclose(hf.calc_rdmat(2, np.eye(2)), expected)
    da, db = hf.calc_udmat([2, 1], np.eye(2), np.eye(2))
    assert da.shape == db.shape == (2, 2)

    uhf = hf.UHF(mole)
    assert uhf.mole is mole


def test_ks_030():
    from pywfn.qmcal import guess, ks

    assert ks.MAX_MEM > 0
    assert ks.MAX_SCF > 0
    assert ks.SCREEN > 0
    block = ks.GridBlock(0, 10, 0, 0.0, 1.0, [0, 1])
    assert block.eaos == [0, 1]
    assert ks.GridBlock.batch_size(10) > 0

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    dft = ks.DFT.new_rks(mole, "b3lyp", 10, 14, True, guess.Guess.Sad)
    assert dft.nrad == 10
    assert dft.nsph == 14
    assert dft.nato > 0
    assert dft.ngrid > 0
    nblock, avg, mx = dft.eao_stats()
    assert nblock == len(dft.blocks)
    assert avg <= mx
    assert dft.func.name() == "B3LYP"
    assert dft.spin == ks.Spin.Rks

    rho = dft.calc_rho(mole.get_dmat("raw"))
    assert len(rho.rho) == len(rho.sigma) == dft.ngrid
    assert rho.grad.shape == (dft.ngrid, 3)

    dft.tol = 1e-6
    assert dft.tol == 1e-6


def test_lks_pi_ks_030():
    from pywfn.qmcal import guess, lks, pi_ks

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    lk = lks.LKS.with_grid(mole, 10, 74, "b3lyp", None, guess.Guess.Sad)
    assert lk.guess.name() == "sad"
    assert lk.npi_elec is None

    block = pi_ks.PiBlock([0, 1])
    assert block.atoms == [0, 1]
    assert block.electrons is None
    assert pi_ks.PiBlock.with_electrons([0, 1], 2.0).electrons == 2.0
    assert "Free" in repr(pi_ks.PiConstraint.Free)
    assert "Atomic" in repr(pi_ks.PiConstraint.Atomic)
    assert "Selective" in repr(pi_ks.PiConstraint.Selective([True, False]))
    assert "Blocks" in repr(pi_ks.PiConstraint.Blocks([block]))
    assert "Selective" in repr(pi_ks.PiConstraint.from_interact([True, False]))

    pk = pi_ks.PiKs.with_grid(mole, 10, 74, "b3lyp")
    assert pk.nrad == 10
    assert pk.lsph == 74
    assert pk.tol > 0


def test_energy_and_io_030():
    from pywfn.props.bondprop import energy as bond_energy
    from pywfn.props.moleprop import energy as mole_energy
    from pywfn.reader.fch import FchReader
    from pywfn.writer import FchWriter

    mole = Mole.from_file(f"{root}/moles/C2H4.out")
    cal = bond_energy.Calculator(mole)
    assert cal.func is None
    cal2 = bond_energy.Calculator.with_func(mole, "b3lyp")
    assert cal2.func.name() == "B3LYP"
    assert bond_energy.InteractionEnergy is not None
    assert bond_energy.InteractionDecomposition is not None

    ecal = mole_energy.Calculator(mole)
    assert ecal.func is None
    ecal2 = mole_energy.Calculator.with_func(mole, "b3lyp")
    assert ecal2.func.name() == "B3LYP"
    ecal2.set_func("pbe0")
    assert ecal2.func.name() == "PBE0"

    writer = FchWriter.from_mole(mole)
    assert writer.route is None
    writer.route = "#p b3lyp/6-31g(d) opt"
    assert writer.route == "#p b3lyp/6-31g(d) opt"

    reader = FchReader.from_path(str(root / "moles" / "C6H6.fch"))
    job = reader.read_gau_job()
    assert job is None or hasattr(job, "job_type")


if __name__ == "__main__":
    test_utils()
    test_maths_basic()
    test_datas()
    test_editor()
    test_base_extras()
    test_props_extras()
    test_reader_extras()
    test_rsxcs()
    test_rsxcs_040()
    test_engine_and_ks_040()
    test_bond_interaction_open_shell_050()
    test_march()
    test_base_030()
    test_guess_030()
    test_hf_030()
    test_ks_030()
    test_lks_pi_ks_030()
    test_energy_and_io_030()
