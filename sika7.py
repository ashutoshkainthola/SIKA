"""
SIKA - Stress-Integrated Kinematic Analysis
Single-file edition. SIKA 7 (sika8 manuscript).
Run python sika7.py --batseri for the eight dry NF scenario analyses.
Without this option the original interactive analysis is retained.

Open this file in any Python IDE - Spyder, PyCharm, VS Code, IDLE - and run
it.  Nothing else is needed and nothing else is imported: no interface, no
launcher, no other SIKA file.  It prints the full analysis and draws all nine
figures.

Needs numpy, matplotlib and scipy.  If any is missing:
    pip install numpy matplotlib scipy

SCOPE. Planar screening resolves ambient stress on individual joints.
For conventional wedge candidates the same mobilisation is reported
separately on each bounding plane. Wedge equilibrium is not established.

Toppling includes conventional flexural screening and optional isolated-block and
fixed-base column mechanics. These gravity/local-load models are independent
of the ambient stress tensor; ambient M is not a toppling stability measure.
No interacting-column equilibrium or progressive failure solver is included.

The program asks for its inputs every time it runs, including from an IDE
console - Spyder, PyCharm, VS Code, IDLE and Jupyter all work. Press Enter
at any prompt to keep the value shown in brackets, so pressing Enter the
whole way through runs the worked example of Chapter 3, a 15 m highway cut
in Himalayan phyllite. The questions come in groups; answer n to a group
heading to leave that group alone, or y at the very first question to skip
all the questions and run.

Only when a read genuinely cannot succeed - output piped to a file, a
packaged launch with no console at all - are the questions skipped and the
INPUTS block below used as it stands. The run never hangs waiting for an
answer that cannot arrive. Set ASK_FOR_INPUTS = False in the SWITCHES
block below to turn the questions off permanently.

Either way the INPUTS block below is the starting point, and every entry in
it is explained in the Parameter Reference.

RATIFIED VALUES.  Every quantity below was changed during revision and is
recorded here so that the file documents its own provenance.  Each is set in
BOTH the INPUTS block and DEFAULTS; self test T13 fails if the two ever
diverge again, because the program runs on dict(DEFAULTS) updated by INPUTS
and a value left behind in one silently overrides the other.

  depth_multiple = 2.0
      Baseline reference depth is exactly 2H, without clipping. This is a
      modelling assumption, not a measured stress depth.

  mu = 0.85
      Demonstration default only. The revised SIKA6 manuscript uses 0.70
      and 0.85 as co-equal dry regional stress scenarios. Byerlee's
      low-stress branch motivates 0.85; actual shallow joint friction
      varies, and neither value is a measured regional coefficient.
      See the batch script for the manuscript configuration.

  k_cap = 3.5
      Prescribed numerical ceiling, not a measured regional stress bound.
      The regime-specific frictional constraint is also enforced. At
      R=0.5 in reverse faulting, the frictional upper limit is about
      3.017 at mu=0.70 and 3.757 at mu=0.85; the controlling constraint
      can therefore differ between scenarios. Normal faulting requires
      k <= 1 and can reduce a raw Sheorey estimate to isotropy.

  D = 0.0 and D_regional = 0.0, now two separate parameters
      D is the blast-damaged skin of the excavated face, a few metres thick,
      and it reaches nothing in the ambient tensor.  D_regional is
      disturbance of the mass actually carrying the regional field and is
      the only disturbance term that moves the stress ratio.  They were one
      parameter until this revision, which let a blasting assumption
      propagate into a regional stress estimate.  T12 fails if the near-face
      factor moves the ratio by any amount.

  SKI_M_CAP = 3.0
      The mobilisation ratio is unbounded above, so a single lightly loaded
      surface would compress every other site to the bottom of any ranking.
      Three is presentational, not mechanical.

WHAT THIS VERSION DOES NOT DO.  There is no topographic correction, no
excavation-induced stress redistribution, no free-surface operator, no decay
length, no sampling offset, no crest-to-toe profile and no stress-derived
admissible cut angle.  The ambient regional tensor is evaluated at one depth
and resolved onto orientations; the face angle enters the kinematic screen
only.  A mobilisation ratio is not a factor of safety, and a surface at or
above unity is reported as vulnerable, not as failing.  Nothing here has
been validated against field performance.

Department of Geology, Institute of Science, Banaras Hindu University.
"""
from __future__ import annotations

# =====================================================================
#  INPUTS - edit these, then run the file
# =====================================================================

INPUTS = dict(
    # Optional toppling geometry by exact joint-set name. Empty = screening only.
    # See toppling_results() for schema. Never infer geometry from JRC scale length.
    toppling_geometry = {},
    project_name = "Worked example - Himalayan road cut",
    analyst      = "",

    # --- site and geometry -------------------------------------------
    gamma        = 25.0,    # unit weight of the rock              kN/m3
    z_ref        = 0.0,     # 0 = depth_multiple x H_cut                m
    depth_multiple = 2.0,   # reference-depth heuristic: 2 x H_cut (without clipping)
    H_cut        = 15.0,    # height of the cut                        m
    psi_f        = 70.0,    # dip of the cut face                    deg
    alpha_f      = 150.0,   # dip direction of the cut face          deg
    beta         = 35.0,    # natural hillside angle                 deg

    # --- rock mass ---------------------------------------------------
    GSI          = 55.0,    # Geological Strength Index
    D            = 0.0,     # NEAR-FACE disturbance: the blast-damaged skin
                            # of the cut. Does NOT reach the ambient tensor
    D_regional   = 0.0,     # disturbance of the REGIONAL mass at the
                            # reference depth. Normally 0. This is the only
                            # disturbance term that moves the stress ratio
    nu           = 0.25,    # Poisson's ratio
    E_override   = 0.0,     # measured rock-mass modulus, GPa (0 = off)

    # --- regional stress ---------------------------------------------
    regime       = "RF",    # "NF" normal | "SS" strike-slip | "RF" reverse
    R            = 0.5,     # stress ratio (sigma2-sigma3)/(sigma1-sigma3)
    alpha_H      = 20.0,    # azimuth of S_Hmax, clockwise from north  deg
    # Single-site demonstration default; the manuscript runs 0.70 and 0.85
    # as co-equal prescribed regional friction scenarios.
    mu           = 0.85,    # crustal friction coefficient
    # Numerical ceiling, applied in addition to the regime-specific bound.
    k_cap        = 3.5,     # cap on k; the admissibility ceiling also applies
    k_override   = 0.0,     # measured k (0 = use Sheorey's relation).
                            # Needed for extensional and cratonic settings
    u            = 0.0,     # pore pressure on the joints             MPa

    # --- joint surface -----------------------------------------------
    phi_b        = 30.0,    # basic friction angle, from a tilt test  deg
    r_wet        = 32.0,    # Schmidt rebound, wet joint wall
    R_dry        = 45.0,    # Schmidt rebound, dry sawn rock
    JRC0         = 8.0,     # laboratory joint roughness coefficient
    L_n          = 0.5,     # in-situ block length                      m
    L_0          = 0.1,     # laboratory reference length               m
    phi_cap      = 70.0,    # cap on the mobilised friction angle     deg

    # --- kinematics and sampling -------------------------------------
    lateral      = 20.0,    # lateral limit for planar sliding        deg
    soft         = 5.0,     # softening width of the graded test      deg
    scan_trend   = 150.0,   # scanline trend                          deg
    scan_plunge  = 0.0,     # scanline plunge                         deg

    # --- discontinuity sets ------------------------------------------
    sets = [
        {"name": "S1 foliation", "dip": 42.0, "dip_dir": 158.0},
        {"name": "J1",           "dip": 75.0, "dip_dir": 65.0},
        {"name": "J2",           "dip": 68.0, "dip_dir": 250.0},
    ],

    # --- what to compute ---------------------------------------------
    grid_step    = 2.0,     # orientation sweep step                  deg
    do_mc        = True,    # Monte Carlo uncertainty propagation
    mc_samples   = 20000,
    mc_seed      = 20261118,  # fixed, so a run is reproducible
    do_sens      = True,    # one-at-a-time sensitivity
)

# =====================================================================
#  SWITCHES
# =====================================================================

ASK_FOR_INPUTS = True       # True  = ask for the inputs when the file is
                            #         run from a terminal. Every prompt
                            #         shows the value above in brackets;
                            #         press Enter to keep it. With no
                            #         console to type into, the questions
                            #         are skipped automatically and the
                            #         INPUTS block above is used as it
                            #         stands.
                            # False = never ask; always use INPUTS.

SHOW_PLOTS  = True          # draw the figures on screen
SAVE_FOLDER = "sika_output" # where to write report, tables, figures
                            # set to None to write nothing
GREYSCALE   = False         # True for black-and-white figures
PLOT_DPI    = 150           # raise to 300 for publication files

PLOT_STYLE  = "ggplot"      # any matplotlib style sheet name, or None to
                            # leave the current rcParams alone
FONT_FAMILY = "Noto Sans"   # preferred figure font. If it is not installed
                            # the next available face in PL._FONT_FALLBACK
                            # is used and a one-line note is printed, so a
                            # missing font never stops a run. On Debian or
                            # Ubuntu: apt install fonts-noto-core; elsewhere
                            # the family is free from Google Fonts.

# =====================================================================
#  Everything below is the library.  You do not need to read it to use
#  the program, but nothing is hidden: it is the same code as the
#  multi-file package, concatenated.
# =====================================================================


import os
from datetime import datetime
import matplotlib
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon
import csv
import json
import math
import numpy as np


# =====================================================================
#  Cross-module aliases.  In the multi-file package each module
#  referred to its siblings by a short name (sk, C, SA, PL, RP).  Here
#  everything lives in one namespace, so those names must point back at
#  this namespace.  The lookup is late-bound: an attribute is resolved
#  against globals() at call time, so these aliases are safe to define
#  here, above every definition, and they do not depend on the module
#  having been registered in sys.modules.
# =====================================================================
class _SelfNamespace:
    """Attribute access forwarded to this file's own global namespace.

    Reads AND writes both go to globals(), because the run driver sets
    module-level state through an alias (PL.MODE = ...).
    """
    __slots__ = ()

    def __getattr__(self, name):
        try:
            return globals()[name]
        except KeyError:
            raise AttributeError(name) from None

    def __setattr__(self, name, value):
        globals()[name] = value

    def __delattr__(self, name):
        try:
            del globals()[name]
        except KeyError:
            raise AttributeError(name) from None


sk = C = SA = PL = RP = _SelfNamespace()


# =====================================================================
#  skinem.py
# =====================================================================

D2R = np.pi / 180.0
R2D = 180.0 / np.pi

# ---------------------------------------------------------------- stress
def sheorey_k(E_h_GPa, z_m):
    """Sheorey (1994): k = 0.25 + 7 E_h (0.001 + 1/z). E_h in GPa, z in m."""
    return 0.25 + 7.0 * E_h_GPa * (0.001 + 1.0 / z_m)


def frictional_limit(mu=0.6):
    """Sibson (1974) critically stressed crust limit on (S1-Pp)/(S3-Pp)."""
    return (np.sqrt(mu ** 2 + 1.0) + mu) ** 2


def split_horizontal(Sv, k, R, regime):
    """Split 2k*Sv into S_Hmax, S_hmin using stress ratio R=(S2-S3)/(S1-S3)."""
    regime = regime.upper()
    if not 0.0 <= R <= 1.0:
        raise ValueError("R must be in [0,1]")
    if k == 1.0 and regime in ('RF', 'NF', 'SS'):
        return Sv, Sv
    if regime == 'RF':                       # S1=SH, S2=Sh, S3=Sv
        SH = Sv * (2 * k - 1 + R) / (1 + R)
        Sh = Sv * (2 * k * R + 1 - R) / (1 + R)
    elif regime == 'NF':                     # S1=Sv, S2=SH, S3=Sh
        Sh = Sv * (2 * k - R) / (2 - R)
        SH = 2 * k * Sv - Sh
    elif regime == 'SS':                     # S1=SH, S2=Sv, S3=Sh
        if abs(1 - 2 * R) < 1e-9:
            # R = 0.5 puts S_v exactly midway between the two horizontals,
            # which forces k = 1 and leaves the differential stress free:
            # S_H = S_v + d and S_h = S_v - d satisfy both constraints for
            # any d.  The state is indeterminate, not impossible, so the
            # symmetric member d = 0 is returned rather than raising.  It
            # used to raise unconditionally, and since clamp_k now pins k to
            # exactly 1 for this case every strike-slip run at R = 0.5 took
            # the exception path.  validate() already warns that R near 0.5
            # forces k = 1; to get a differential stress, move R off 0.5 or
            # supply k_override.
            if abs(k - 1.0) > 1e-6:
                raise ValueError(f"SS with R=0.5 requires k=1, not {k:.3f}")
            return Sv, Sv
        Sh = Sv * (1 - 2 * k * R) / (1 - 2 * R)
        SH = 2 * k * Sv - Sh
    else:
        raise ValueError("regime must be NF, SS or RF")
    order = {'NF': (Sv, SH, Sh), 'SS': (SH, Sv, Sh), 'RF': (SH, Sh, Sv)}[regime]
    tol = 1e-12 * max(1.0, abs(Sv), abs(SH), abs(Sh))
    if not (order[0] + tol >= order[1] and order[1] + tol >= order[2]):
        raise ValueError(f"{regime} inconsistent with k={k:.3f}, R={R:.3f}")
    return SH, Sh


def split_horizontal_array(Sv, k, R, regime):
    """Vectorised twin of split_horizontal, element for element.

    The Monte Carlo used to carry its own copy of these three formulae.  A
    copy drifts: that one clipped k at the constant cap alone, so about a
    quarter of every sample set was not a valid state for the declared
    regime, and its strike-slip branch divided by (1 - 2R) while R was being
    sampled uniformly across 0.5, which put the singularity in the middle of
    the sampled range.  Both paths now go through the same arithmetic, and
    the self test pins them to each other.

    No raise: inputs are expected to have passed clamp_k, which guarantees
    the Andersonian band, and the strike-slip pole at R = 0.5 is resolved to
    the symmetric member exactly as the scalar routine does.
    """
    Sv = np.asarray(Sv, float)
    k = np.asarray(k, float)
    R = np.asarray(R, float)
    regime = str(regime).upper()
    if regime == 'RF':
        SH = Sv * (2 * k - 1 + R) / (1 + R)
        Sh = Sv * (2 * k * R + 1 - R) / (1 + R)
    elif regime == 'NF':
        Sh = Sv * (2 * k - R) / (2 - R)
        SH = 2 * k * Sv - Sh
    elif regime == 'SS':
        den = 1.0 - 2.0 * R
        near = np.abs(den) < 1e-9
        safe = np.where(near, 1.0, den)          # keep the divide finite
        Sh = np.where(near, Sv, Sv * (1 - 2 * k * R) / safe)
        SH = np.where(near, Sv, 2 * k * Sv - Sh)
    else:
        raise ValueError("regime must be NF, SS or RF")
    # Exact limiting solution for k=1 (SS at R=0.5 is underdetermined).
    SH = np.where(k == 1.0, Sv, SH)
    Sh = np.where(k == 1.0, Sv, Sh)
    return SH, Sh


def check_admissible(SH, Sh, Sv, regime, Pp=0.0, mu=0.6):
    S1, S3 = {'NF': (Sv, Sh), 'SS': (SH, Sh), 'RF': (SH, Sv)}[regime.upper()]
    if S3 - Pp <= 0:
        return np.inf, frictional_limit(mu), False
    r = (S1 - Pp) / (S3 - Pp)
    L = frictional_limit(mu)
    return r, L, r <= L + 1e-12 * max(1.0, L)


def build_ambient_tensor(Sv, k, R, alpha_H, regime='RF', mu=0.6):
    """Far-field tensor in ENU, compression-positive.

    mu reaches check_admissible.  It used to be fixed at 0.6 here with no
    way to pass it, so a caller working at mu = 0.5 was told a state was
    admissible when it was not: the reported limit was 3.119 instead of the
    2.618 their own friction coefficient allows.
    """
    SH, Sh = split_horizontal(Sv, k, R, regime)
    a = alpha_H * D2R
    s = np.zeros((3, 3))
    s[0, 0] = SH * np.sin(a) ** 2 + Sh * np.cos(a) ** 2
    s[1, 1] = SH * np.cos(a) ** 2 + Sh * np.sin(a) ** 2
    s[0, 1] = s[1, 0] = (SH - Sh) * np.sin(a) * np.cos(a)
    s[2, 2] = Sv
    r, L, ok = check_admissible(SH, Sh, Sv, regime, mu=mu)
    if SH == Sh == Sv:
        s = np.eye(3) * Sv
    return s, {'S_Hmax': SH, 'S_hmin': Sh, 'S_v': Sv, 'k': k, 'R': R,
               'regime': regime, 'mu': mu, 'fric_ratio': r, 'fric_limit': L,
               'admissible': ok}


def compatible_regimes(k):
    out = []
    if k > 1.0: out += ['RF', 'SS']
    if k < 1.0: out += ['NF', 'SS']
    if abs(k - 1.0) < 1e-6: out = ['SS']
    return out

# ------------------------------------------------------------ frame maths
def normal_vector(dip, dip_dir):
    p, a = dip*D2R, dip_dir*D2R
    return np.array([np.sin(a)*np.sin(p), np.cos(a)*np.sin(p), np.cos(p)])


def resolve(sigma, dip, dip_dir, u=0.0):
    n = normal_vector(dip, dip_dir)
    t = sigma @ n
    sn = float(n @ t); sne = sn - u
    tv = t - sn*n
    if np.array_equal(sigma, np.eye(3)*sigma[2,2]):
        sn = float(sigma[2,2]); sne = sn-u; tv = np.zeros(3)
    tau = float(np.linalg.norm(tv))
    tensile = sne <= 0
    Ts = np.inf if tensile else tau/sne
    sv = tv/tau if tau > 1e-12 else np.zeros(3)
    if sv[2] > 0: sv = -sv
    trend = np.degrees(np.arctan2(sv[0], sv[1])) % 360.0
    plunge = np.degrees(np.arcsin(np.clip(-sv[2], -1, 1)))
    a, p = dip_dir*D2R, dip*D2R
    dvec = np.array([np.sin(a)*np.cos(p), np.cos(a)*np.cos(p), -np.sin(p)])
    # Angle between two unit vectors as atan2(|cross|, dot), not acos(dot).
    # acos is ill-conditioned wherever the answer is near zero, which here
    # is the common case: pure dip-slip.  Its error goes as sqrt of the
    # error in the dot product, so a dot of 1 - 1.1e-16, the best a double
    # can do, already reports 8.5e-7 degrees of rake deviation -- within one
    # unit in the last place of the 1e-6 tolerance the self test used.  The
    # test then passed or failed depending on the BLAS the machine happened
    # to link, which is how it came to fail for one user and not here.
    # atan2 of the cross and dot products is stable at both ends and gives
    # 7.8e-15 degrees for the same case.
    rake = (np.degrees(np.arctan2(float(np.linalg.norm(np.cross(sv, dvec))),
                                  float(sv @ dvec)))
            if tau > 1e-12 else 0.0)
    strike = np.array([np.cos(a), -np.sin(a), 0.0])
    return {'signed_dip_traction': float(tv @ dvec), 'signed_strike_traction': float(tv @ strike),
            'sigma_n': sn, 'sigma_n_eff': sne, 'tau': tau, 'Ts': Ts,
            'slip_vec': sv, 'signed_shear_traction': tv, 'slip_trend': trend, 'slip_plunge': plunge,
            'rake_dev': rake, 'tensile': tensile}


def scale_correct(JRC0, JCS0, Ln, L0=0.1):
    """Barton & Bandis (1982) block-size corrections."""
    r = Ln/L0
    return JRC0*r**(-0.02*JRC0), JCS0*r**(-0.03*JRC0)


def phi_r_from_schmidt(phi_b, r_wet, R_dry):
    """Barton & Choubey (1977)."""
    return (phi_b - 20.0) + 20.0*(r_wet/R_dry)


def JCS_from_schmidt(gamma, R_L):
    """Deere & Miller (1966) correlation: log10(JCS)=0.00088*gamma*R(L)+1.01."""
    return 10.0**(0.00088*gamma*R_L + 1.01)


def phi_mob(sne, JRC_n, JCS_n, phi_r, cap=70.0):
    """Barton & Choubey (1977) mobilised peak friction angle, capped."""
    s = np.asarray(sne, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        phi = JRC_n*np.log10(JCS_n/np.where(s > 0, s, np.nan)) + phi_r
    phi = np.minimum(phi, cap)
    # A non-positive mobilised angle means tan(phi) <= 0, which would make M
    # negative or infinite and read as a very safe joint.  It cannot happen
    # from a valid phi_r (validate rejects those), so if it appears the
    # inputs are wrong and NaN is the honest answer rather than a number.
    phi = np.where(phi > 0.0, phi, np.nan)
    ratio = s/JCS_n
    return phi, (ratio > 0.01) & (ratio < 0.3)


def M_ratio(tau, sne, JRC_n, JCS_n, phi_r, cap=70.0):
    phi, valid = phi_mob(sne, JRC_n, JCS_n, phi_r, cap)
    s = np.asarray(sne, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        M = np.asarray(tau, float)/(s*np.tan(phi*D2R))
    return np.where(s > 0, M, np.nan), phi, valid


def solid_angle_weight(DIP, DIR, d_dir):
    """Relative area each (dip, dip_dir) node covers on the hemisphere.

    The grid is uniform in dip and dip direction, which is NOT uniform on the
    sphere, so counting nodes is not measuring area.  A pole plunges
    90 - dip, and the solid-angle element at plunge p is cos(p) dp dtheta,
    hence a weight of sin(dip).  Nodes at dip 0 are all the same horizontal
    plane and correctly receive zero weight; at dip 90 the weight is one.

    The 0 and 360 degree meridians are the same orientations, so with a grid
    that runs inclusive the first and last columns are duplicates and each
    takes half weight.
    """
    W = np.sin(np.asarray(DIP, float) * D2R)
    closed = np.isclose(np.asarray(DIR, float).max(), 360.0)
    if closed and W.ndim == 2 and W.shape[1] > 1:
        W = W.copy()
        W[:, 0] *= 0.5
        W[:, -1] *= 0.5
    return W


def area_fraction(mask, W):
    """Fraction of the hemisphere where mask is True, by solid angle."""
    mask = np.asarray(mask, bool)
    tot = float(np.sum(W))
    return float(np.sum(W[mask]) / tot) if tot > 0 else 0.0


def sweep_orientations(sigma, JRC_n, JCS_n, phi_r, u=0.0,
                       d_dip=1.0, d_dir=1.0, cap=70.0):
    dips = np.arange(0.0, 90.0+d_dip, d_dip)
    dirs = np.arange(0.0, 360.0+d_dir, d_dir)
    DIP, DIR = np.meshgrid(dips, dirs, indexing='ij')
    p, a = DIP*D2R, DIR*D2R
    n = np.stack([np.sin(a)*np.sin(p), np.cos(a)*np.sin(p), np.cos(p)], -1)
    t = np.einsum('ij,...j->...i', sigma, n)
    sn = np.einsum('...i,...i->...', n, t)
    sne = sn - u
    tv = t - sn[..., None]*n
    if np.array_equal(sigma, np.eye(3)*sigma[2,2]):
        sn = np.full_like(sn, sigma[2,2]); sne = sn-u; tv = np.zeros_like(tv)
    tau = np.linalg.norm(tv, axis=-1)
    M, PHI, VALID = M_ratio(tau, sne, JRC_n, JCS_n, phi_r, cap)
    dvec = np.stack([np.sin(a)*np.cos(p), np.cos(a)*np.cos(p), -np.sin(p)], -1)
    with np.errstate(invalid='ignore', divide='ignore'):
        sv = tv/np.where(tau[..., None] > 1e-12, tau[..., None], np.nan)
    sv = np.where(sv[..., 2:3] > 0, -sv, sv)
    RAKE = np.degrees(np.arccos(np.clip(
        np.einsum('...i,...i->...', sv, dvec), -1, 1)))
    return {'dips': dips, 'dirs': dirs, 'DIP': DIP, 'DIR': DIR, 'M': M,
            'PHI': PHI, 'SIGN': sne, 'TAU': tau, 'RAKE_DEV': RAKE,
            'TENSILE': sne <= 0, 'VALID': VALID,
            'W': solid_angle_weight(DIP, DIR, d_dir)}

# ------------------------------------------------------------- kinematics
def equal_area_pole(dip, dip_dir):
    """Lower-hemisphere equal-area (Schmidt) coordinates of the POLE."""
    plunge = 90.0 - np.asarray(dip, float)
    trend = (np.asarray(dip_dir, float) + 180.0) % 360.0
    r = np.sqrt(2.0)*np.sin((90.0 - plunge)*D2R/2.0)
    return r*np.sin(trend*D2R), r*np.cos(trend*D2R)


def daylight_envelope(dip_face, dir_face, npts=361):
    b = np.linspace(-89.9, 89.9, npts)
    psi = np.degrees(np.arctan(np.tan(dip_face*D2R)*np.cos(b*D2R)))
    return equal_area_pole(psi, dir_face + b)


def K_planar(dip, dip_dir, dip_face, dir_face, lateral=20.0, soft=5.0):
    def ramp(x):
        return 1.0/(1.0+np.exp(-x/max(soft, 1e-6))) if soft > 0 else (x > 0)*1.0
    da = (np.asarray(dip_dir, float) - dir_face + 180.0) % 360.0 - 180.0
    app = np.degrees(np.arctan2(np.sin(dip_face*D2R)*np.maximum(0,np.cos(da*D2R)), np.cos(dip_face*D2R)))
    dl = ramp(app - np.asarray(dip, float))
    return dl*ramp(lateral - np.abs(da))



def K_topple(dip, dip_dir, dip_face, dir_face, phi, lateral=30.0, soft=5.0):
    """
    Graded kinematic feasibility for FLEXURAL TOPPLING.
    Goodman & Bray (1976) interlayer slip criterion:

        (90 - psi_p) + phi  <=  psi_f        [planes dip INTO the face]
        | alpha_p - alpha_f - 180 |  <=  lateral

    Pass the conventional basic/interlayer friction angle. Ambient peak
    friction is not substituted in this geometric test.

    Returns a value on [0, 1]; soft = 0 recovers the classical hard test.
    """
    def ramp(x):
        return 1.0 / (1.0 + np.exp(-x / max(soft, 1e-6))) if soft > 0 else (x > 0) * 1.0
    slip = ramp(np.asarray(dip_face, float)
                - ((90.0 - np.asarray(dip, float)) + np.asarray(phi, float)))
    da = (np.asarray(dip_dir, float) - dir_face - 180.0 + 180.0) % 360.0 - 180.0
    return slip * ramp(lateral - np.abs(da))


def topple_slip_limit_radius(dip_face, phi):
    """Equal-area radius of the Goodman & Bray slip limit. Poles OUTSIDE this
    circle (and inside the lateral limits) are toppling-critical."""
    return np.sqrt(2.0) * np.sin(np.radians(90.0 - dip_face + phi) / 2.0)


def required_face_dip_topple(dip, phi):
    """Face dip required for flexural toppling of a set dipping `dip` into the
    face, at friction angle `phi`. Values above 90 deg are unattainable."""
    return (90.0 - np.asarray(dip, float)) + np.asarray(phi, float)


def wedge_screen(sets, psi_f, alpha_f, phi, per_set=None):
    """Screen intersections with basic friction. Four arguments give legacy geometry.
    Optional analyse_set results keyed by name add separate ambient diagnostics.
    A and B follow input order. Signed components use the upward plane normals
    and downward intersection; they are logged only. M_max orders records only.
    """
    out = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            n1 = normal_vector(sets[i]["dip"], sets[i]["dip_dir"])
            n2 = normal_vector(sets[j]["dip"], sets[j]["dip_dir"])
            v = np.cross(n1, n2)
            nv = float(np.linalg.norm(v))
            if nv < 1e-9:
                continue                       # parallel sets: no wedge
            v = v / nv
            if v[2] > 0:
                v = -v                         # take the downward end
            plunge = math.degrees(math.asin(min(1.0, max(-1.0, -v[2]))))
            trend = math.degrees(math.atan2(v[0], v[1])) % 360.0
            d = (trend - alpha_f + 180.0) % 360.0 - 180.0
            if abs(d) >= 90.0:
                app = 0.0                      # line trends into the hill
            else:
                app = math.degrees(math.atan(math.tan(psi_f * D2R)
                                             * math.cos(d * D2R)))
            # included angle between the two planes, which says how far the
            # wedge is from degenerating into the planar case
            incl = math.degrees(math.acos(min(1.0, abs(float(n1 @ n2)))))
            daylights = bool(abs(d) < 90.0-1e-9 and plunge < app-1e-9)
            out.append(dict(
                pair="%s x %s" % (sets[i]["name"], sets[j]["name"]),
                plunge=plunge, trend=trend, face_apparent_dip=app,
                included_angle=180.0 - incl,
                daylights=daylights,
                slides=bool(daylights and plunge > phi)))
            if per_set is not None:
                row = out[-1]
                row.update(margin_daylight=app - plunge, margin_friction=plunge - phi)
                for label, idx in (("A", i), ("B", j)):
                    plane = per_set[sets[idx]["name"]]
                    row["M_" + label] = float(plane["M"])
                    row["valid_" + label] = bool(plane["valid"])
                    row["tau_along_L_" + label] = float(v @ plane["signed_shear_traction"])
                row["M_max"] = float(np.fmax(row["M_A"], row["M_B"]))
    if per_set is not None:
        out.sort(key=lambda w: -w["M_max"] if np.isfinite(w["M_max"]) else math.inf)
    return out


# The mobilisation ratio is unbounded above: a surface carrying almost no
# normal stress returns an arbitrarily large value, and a single such
# surface would compress every other site into the bottom of any ranking
# built on it.  SKI therefore saturates M at this value before scaling.
# Three is a presentational choice and not a mechanical threshold: it is
# far enough above unity that the ordering of vulnerable surfaces is
# preserved, and close enough that the scale stays readable.  Anything
# at the cap is reported as "at or above 3" rather than by its value.
SKI_M_CAP = 3.0


def SKI(K, M, cap=SKI_M_CAP):
    return 100.0*np.asarray(K)*np.clip(np.asarray(M), 0, cap)/cap


def quadrant(K, M, Kt=0.5, Mt=1.0):
    if K >= Kt and M >= Mt: return 'I'
    if K >= Kt and M < Mt:  return 'II'
    if K < Kt and M >= Mt:  return 'III'
    return 'IV'


def terzaghi_weight(dip, dip_dir, scan_trend, scan_plunge=0.0, min_bias=15.0):
    """Terzaghi (1965) scanline weight W = 1/sin(alpha), alpha = angle between
    the discontinuity PLANE and the scanline. Capped at min_bias."""
    n = normal_vector(dip, dip_dir)
    t, p = scan_trend*D2R, scan_plunge*D2R
    s = np.array([np.sin(t)*np.cos(p), np.cos(t)*np.cos(p), -np.sin(p)])
    alpha = 90.0 - np.degrees(np.arccos(np.clip(abs(n @ s), 0, 1)))
    alpha = max(alpha, min_bias)
    return 1.0/np.sin(alpha*D2R), alpha

# ------------------------------------------------------------- self tests
def self_test(verbose=True):
    ok = True
    s = np.diag([0.0, 0.0, 5.0])
    for psi in [10, 25, 40, 55, 70, 85]:
        if abs(resolve(s, psi, 135.0)['Ts'] - np.tan(psi*D2R)) > 1e-9:
            ok = False; print(f"  FAIL T1 dip {psi}")
    if verbose and ok: print("  PASS T1  Ts = tan(psi) under uniaxial vertical stress")

    if abs(resolve(s, 40.0, 135.0)['rake_dev']) > 1e-6:
        ok = False; print("  FAIL T2")
    elif verbose: print("  PASS T2  pure dip-slip under gravity alone")

    for reg, k, R in [('RF', 2.0, 0.5), ('NF', 0.7, 0.3), ('SS', 1.5, 0.3)]:
        SH, Sh = split_horizontal(1.0, k, R, reg)
        if abs((SH+Sh)/2 - k) > 1e-9: ok = False; print(f"  FAIL T3 mean {reg}")
        S1, S2, S3 = {'NF': (1.0, SH, Sh), 'SS': (SH, 1.0, Sh),
                      'RF': (SH, Sh, 1.0)}[reg]
        if abs((S2-S3)/(S1-S3) - R) > 1e-9: ok = False; print(f"  FAIL T3 R {reg}")
    if verbose and ok: print("  PASS T3  split_horizontal reproduces k and R (NF/SS/RF)")

    # T4  Sheorey's ratio must fall monotonically with depth and cross
    # unity exactly where sheorey_band says it does.  That crossing is the
    # upper bound on the reference depth, so an error in it would silently
    # put a case study into a hydrostatic state.
    bad4=[]
    for GSI in (35.0, 50.0, 65.0, 80.0):
        q=dict(DEFAULTS); q.update(GSI=GSI, D=0.0, E_override=0.0)
        _zq, z1, E_h = sheorey_band(q)
        prev=None
        for zz in np.arange(5.0, 3.0*z1, max(z1/60.0, 0.5)):
            kk=sheorey_k(E_h, float(zz))
            if prev is not None and kk > prev + 1e-12:
                bad4.append(f"GSI {GSI:.0f}: k rose with depth at {zz:.1f} m")
                break
            prev=kk
        if abs(sheorey_k(E_h, z1) - 1.0) > 1e-9:
            bad4.append(f"GSI {GSI:.0f}: k at z1 is "
                        f"{sheorey_k(E_h, z1):.6f}, not 1")
        if not (sheorey_k(E_h, 0.98*z1) > 1.0 > sheorey_k(E_h, 1.02*z1)):
            bad4.append(f"GSI {GSI:.0f}: unity is not bracketed at z1")
    if bad4:
        ok=False; print(f"  FAIL T4 Sheorey depth trend: {bad4[:3]}")
    elif verbose:
        print("  PASS T4  Sheorey ratio falls with depth, crosses unity at z1")

    p, _ = phi_mob(np.array([0.05, 0.5, 2.0]), 6.18, 34.0, 26.0)
    if not (p[0] > p[1] > p[2]): ok = False; print("  FAIL T5")
    elif verbose: print(f"  PASS T5  phi_mob falls with normal stress "
                        f"({p[0]:.1f}/{p[1]:.1f}/{p[2]:.1f} deg)")

    w, a = terzaghi_weight(10.0, 0.0, 0.0, 0.0)
    if abs(w - 1.0/np.sin(max(a, 15.0)*D2R)) > 1e-9: ok = False; print("  FAIL T6")
    elif verbose: print(f"  PASS T6  Terzaghi weighting (W={w:.2f} at alpha={a:.1f} deg)")

    # T7: the two assembly routes agree, and the invariants reproduce the
    # input principal magnitudes.  Guards against a transposed rotation
    # matrix, which leaves a symmetric tensor with the right trace.
    e7 = 0.0
    for aH in [0.0, 20.0, 45.0, 137.0, 300.0]:
        SH, Sh, Sv = 3.454064, 2.477032, 1.5
        a_ = aH*D2R
        eH = np.array([np.sin(a_), np.cos(a_), 0.0])
        eh = np.array([np.cos(a_), -np.sin(a_), 0.0])
        ev = np.array([0.0, 0.0, 1.0])
        s_spec = SH*np.outer(eH, eH) + Sh*np.outer(eh, eh) + Sv*np.outer(ev, ev)
        Q = np.vstack([eH, eh, ev])
        s_rot = Q.T @ np.diag([SH, Sh, Sv]) @ Q
        e7 = max(e7, float(np.abs(s_spec - s_rot).max()))
        e7 = max(e7, abs(float(np.trace(s_spec)) - (SH + Sh + Sv)))
        e7 = max(e7, abs(float(np.linalg.det(s_spec)) - SH*Sh*Sv))
        e7 = max(e7, float(np.abs(np.sort(np.linalg.eigvalsh(s_spec))[::-1]
                                  - np.array([SH, Sh, Sv])).max()))
    if e7 > 1e-12: ok = False; print(f"  FAIL T7  assembly/invariants {e7:.2e}")
    elif verbose: print(f"  PASS T7  assembly routes and invariants agree ({e7:.1e})")

    # T8: the traction split obeys |t|^2 = sigma_n^2 + tau^2 on every plane.
    s8 = build_ambient_tensor(1.5, 1.9771, 0.5, 20.0, 'RF')[0]
    e8 = 0.0
    for p in [5, 23, 42, 61, 88]:
        for a in [0, 73, 158, 241, 319]:
            n = normal_vector(p, a); t = s8 @ n
            sn = float(n @ t); tau = float(np.linalg.norm(t - sn*n))
            e8 = max(e8, abs(float(t @ t) - (sn*sn + tau*tau)))
    if e8 > 1e-12: ok = False; print(f"  FAIL T8  traction split {e8:.2e}")
    elif verbose: print(f"  PASS T8  |t|^2 = sigma_n^2 + tau^2 ({e8:.1e})")

    # T9  The Monte Carlo must reproduce the deterministic chain when every
    # sampled input is frozen at its base value.  Without this the two can
    # drift apart silently, which is exactly what happened: the Monte Carlo
    # kept a private copy of the stress formulae and missed the admissibility
    # bound when the deterministic path gained it.
    e9 = 0.0
    for reg, Rv in (("RF", 0.5), ("NF", 0.4), ("SS", 0.3), ("SS", 0.5)):
        q = dict(DEFAULTS)
        q.update(regime=reg, R=Rv, GSI=55.0, mu=0.6, z_ref=60.0)
        frozen = {key: np.array([q[key]]) for key, _, _ in MC_SPEC}
        frozen["dip"] = np.array([q["sets"][0]["dip"]])
        frozen["dip_dir"] = np.array([q["sets"][0]["dip_dir"]])
        M_mc = float(_mc_eval(q, frozen)[0][0])
        st = stress_chain(q)
        det = analyse_set(q, q["sets"][0], st["sigma"], friction_params(q))
        # Mixed tolerance. A purely relative test divides by zero whenever
        # the state comes out hydrostatic -- which clamp_k now makes a real
        # outcome for NF and for SS at R = 0.5 -- and turns 1e-17 of
        # floating-point noise into an apparent 1e-4 error.
        e9 = max(e9, abs(M_mc - det["M"]) / max(1.0, abs(det["M"])))
    if not np.isfinite(e9) or e9 > 1e-9:
        ok = False
        print(f"  FAIL T9  Monte Carlo disagrees with the chain ({e9:.2e})")
    elif verbose:
        print(f"  PASS T9  frozen Monte Carlo == deterministic ({e9:.1e})")

    # T10  Every Monte Carlo sample must be a legal state for its regime.
    e10 = 1.0
    for reg in ("RF", "NF", "SS"):
        q = dict(DEFAULTS); q.update(regime=reg, mc_samples=4000)
        mc = monte_carlo(q)
        e10 = min(e10, len(mc["M"]) / mc["n"])
    if e10 < 1.0:
        ok = False
        print(f"  FAIL T10 only {100*e10:.1f}% of Monte Carlo samples finite")
    elif verbose:
        print(f"  PASS T10 every Monte Carlo sample admissible (NF/SS/RF)")

    # T11  With no topographic correction the ambient tensor must not
    # contain the face at all.  Changing the face dip, its dip direction or
    # the hillside angle must leave every component untouched; only the
    # reference depth, and through it the cut height, may move it.  This is
    # the defining property of the formulation and the one most easily lost
    # by a later edit.
    e11 = 0.0
    bad11 = []
    for GSI in (40.0, 55.0, 70.0):
        base = dict(DEFAULTS)
        base.update(GSI=GSI, z_ref=60.0, k_override=0.0, E_override=0.0)
        ref = stress_chain(base)["sigma"]
        for key, val in (("psi_f", 35.0), ("psi_f", 85.0),
                         ("alpha_f", 10.0), ("alpha_f", 300.0),
                         ("beta", 5.0), ("beta", 44.0)):
            q = dict(base); q[key] = val
            e11 = max(e11, float(np.abs(stress_chain(q)["sigma"] - ref).max()))
        # The depth rule, by contrast, must move it - unless both heights
        # clip to the same bound, which is correct behaviour and not a
        # failure: a very stiff mass pushes z_q deep enough that two
        # different cuts are both evaluated there.
        qa = resolve_anchor(dict(base, z_ref=0.0, H_cut=10.0))
        qb = resolve_anchor(dict(base, z_ref=0.0, H_cut=30.0))
        a = stress_chain(qa)["sigma"]
        b = stress_chain(qb)["sigma"]
        same_clip = (qa["z_ref_clip"] is not None
                     and qa["z_ref_clip"] == qb["z_ref_clip"])
        if float(np.abs(a - b).max()) < 1e-6 and not same_clip:
            bad11.append(f"GSI {GSI:.0f}: cut height did not move the tensor")
        if same_clip and abs(qa["z_ref"] - qb["z_ref"]) > 1e-6:
            bad11.append(f"GSI {GSI:.0f}: same clip gave different depths")
    if e11 > 1e-12 or bad11:
        ok = False
        print(f"  FAIL T11 ambient tensor depends on the face "
              f"({e11:.2e}) {bad11[:2]}")
    elif verbose:
        print(f"  PASS T11 ambient tensor independent of the face ({e11:.1e})")

    # T12  The two disturbance factors must stay separate.  D describes
    # the blast-damaged skin of the excavated face and must NOT reach the
    # ambient regional tensor, which is evaluated well behind that skin.
    # D_regional describes disturbance of the mass actually carrying the
    # regional field and must reach it.  They were one parameter in
    # earlier versions, which let a blasting assumption propagate into the
    # stress estimate; this test exists to stop that returning.
    bad12 = []
    base = dict(DEFAULTS)
    base.update({"GSI": 55.0, "z_ref": 60.0, "k_override": 0.0,
                 "E_override": 0.0, "D": 0.0, "D_regional": 0.0})
    k0 = stress_chain(base)["k"]
    fp0 = friction_params(base)
    for D in (0.3, 0.7, 1.0):
        q = dict(base); q["D"] = D
        if abs(stress_chain(q)["k"] - k0) > 1e-12:
            bad12.append(f"near-face D={D} moved the regional stress ratio")
        g = dict(base); g["D_regional"] = D
        if abs(stress_chain(g)["k"] - k0) < 1e-9:
            bad12.append(f"D_regional={D} did not reach the stress ratio")
        if stress_chain(g)["k"] > k0 + 1e-12:
            bad12.append(f"D_regional={D} raised the ratio; it must lower it")
        for key in ("JRC_n", "JCS_n", "phi_r"):
            if abs(friction_params(g)[key] - fp0[key]) > 1e-12:
                bad12.append(f"D_regional={D} moved {key} on the strength side")
    # a measured modulus must make the regional factor inert
    e = dict(base); e["E_override"] = 20.0
    if abs(stress_chain(dict(e, D_regional=0.9))["k"]
           - stress_chain(e)["k"]) > 1e-12:
        bad12.append("D_regional still acted despite a measured modulus")
    if bad12:
        ok = False
        print(f"  FAIL T12 disturbance factors: {bad12[:3]}")
    elif verbose:
        print("  PASS T12 near-face D cannot reach the regional tensor; "
              "D_regional can")

    # T13  The depth rule: base value n H, clipped into [z_q, z_1], with
    # an explicitly supplied depth always winning and always flagged as
    # supplied.  The clip must leave the result strictly inside the band,
    # because landing exactly on z_1 is a hydrostatic state and landing
    # exactly on z_q puts the ratio on the ceiling it was meant to avoid.
    bad13 = []
    # The program runs on dict(DEFAULTS) updated by INPUTS, so a value left
    # behind in INPUTS silently overrides the documented default.  That is
    # how the file came to ship with mu = 0.6 and k_cap = 2.8 while the
    # methodology stated 0.85 and 3.5.
    for _k in ("mu", "k_cap", "depth_multiple", "D", "D_regional"):
        if _k not in INPUTS:
            bad13.append(f"INPUTS is missing {_k}, so DEFAULTS governs it "
                         f"silently")
        elif INPUTS[_k] != DEFAULTS[_k]:
            bad13.append(f"INPUTS {_k} = {INPUTS[_k]} contradicts DEFAULTS "
                         f"{_k} = {DEFAULTS[_k]}")
    if abs(DEPTH_MULTIPLE - 2.0) > 1e-12:
        bad13.append(f"DEPTH_MULTIPLE is {DEPTH_MULTIPLE:g}, not 2")
    if abs(float(DEFAULTS["depth_multiple"]) - DEPTH_MULTIPLE) > 1e-12:
        bad13.append(f"DEFAULTS has {DEFAULTS['depth_multiple']:g} but the "
                     f"constant is {DEPTH_MULTIPLE:g}")
    for gsi in (30.0, 45.0, 55.0, 70.0, 85.0):
        for H in (5.0, 12.0, 25.0, 60.0):
            q = dict(DEFAULTS)
            q.update({"GSI": gsi, "H_cut": H, "z_ref": 0.0,
                      "k_override": 0.0, "E_override": 0.0})
            r = resolve_anchor(q)
            if not r["z_ref_from_rule"] or abs(r["z_ref"] - 2*H) > 1e-9 or r["z_ref_clip"] is not None:
                bad13.append("exact 2H rule violated")

            e = dict(q); e["z_ref"] = 60.0
            er = resolve_anchor(e)
            if abs(er["z_ref"] - 60.0) > 1e-12 or er["z_ref_from_rule"]:
                bad13.append("explicit depth overridden or mislabelled")
    if bad13:
        ok = False
        print(f"  FAIL T13 depth rule: {bad13[:3]}")
    elif verbose:
        print(f"  PASS T13 exact {DEPTH_MULTIPLE:g}H; supplied depth honoured and flagged")

    # T14  A hydrostatic ambient state must resolve no shear on any plane.
    # This is the failure the depth rule has to stay clear of: past the
    # depth at which Sheorey's ratio falls to unity the Andersonian floor
    # lifts it back, every principal stress is equal, and every
    # mobilisation ratio collapses to zero whatever the joint does.
    bad14 = []
    sig_hy, _ = sk.build_ambient_tensor(2.0, 1.0, 0.5, 30.0, "RF", 0.6)
    for dip in (15.0, 35.0, 55.0, 75.0):
        for ddir in (10.0, 100.0, 220.0, 330.0):
            r = sk.resolve(sig_hy, dip, ddir, 0.0)
            if abs(r["tau"]) > 1e-9:
                bad14.append(f"{dip:.0f}/{ddir:.0f}: tau {r['tau']:.2e}")
    if bad14:
        ok = False
        print(f"  FAIL T14 hydrostatic state resolves shear: {bad14[:3]}")
    elif verbose:
        print("  PASS T14 hydrostatic state resolves no shear on any plane")

    # T15  The formulation must carry no excavation-induced modification
    # of the stress field, and the three analysis paths must see the same
    # tensor.  Four checks: the relief machinery is gone; the mobilisation
    # ratio of a set does not move with the face angle; the face screen
    # offers no stress-derived cut angle; and the orientation sweep agrees
    # with the deterministic set analysis at the same orientation.
    bad15 = []
    for gone in ("relief_factor", "relieved_tensor", "face_angle_sweep"):
        if gone in globals():
            bad15.append(f"{gone} is still defined")
    q = dict(DEFAULTS)
    q.update({"GSI": 50.0, "H_cut": 20.0, "beta": 35.0, "alpha_f": 150.0,
              "z_ref": 0.0, "k_override": 0.0, "E_override": 0.0,
              "sets": [{"name": "A", "dip": 35.0, "dip_dir": 150.0},
                       {"name": "B", "dip": 52.0, "dip_dir": 140.0},
                       {"name": "C", "dip": 68.0, "dip_dir": 165.0}]})
    ref = kinematic_angle_screen(q)
    if "recommended" in ref:
        bad15.append("the face screen still reports a cut angle")
    for a in (40.0, 60.0, 85.0):
        alt = kinematic_angle_screen(dict(q, psi_f=a))
        for nm, v in alt["per_set"].items():
            if abs(v["M"] - ref["per_set"][nm]["M"]) > 1e-12:
                bad15.append(f"set {nm}: M moved with the face angle")
    # deterministic and swept resolution must agree at the same orientation
    qq = resolve_anchor(q)
    ch = stress_chain(qq)
    fp = friction_params(qq)
    det = analyse_set(qq, qq["sets"][1], ch["sigma"], fp)
    rr = sk.resolve(ch["sigma"], qq["sets"][1]["dip"],
                    qq["sets"][1]["dip_dir"], qq["u"])
    if abs(rr["sigma_n_eff"] - det["sigma_n_eff"]) > 1e-12 or \
       abs(rr["tau"] - det["tau"]) > 1e-12:
        bad15.append("swept and deterministic resolution disagree")
    if bad15:
        ok = False
        print(f"  FAIL T15 stress pathway: {bad15[:3]}")
    elif verbose:
        print("  PASS T15 no excavation modification, one stress pathway, "
              "no stress-derived cut angle")

    # T16  The two criteria must not be ordered.  With a large stress
    # ratio there must exist shallow dips at which this method exceeds
    # unity while the conventional comparator does not, and with a small
    # ratio there must not.  This is the claim of Section 4.4 and it is
    # checked rather than asserted.
    bad16 = []
    q = dict(DEFAULTS)
    q.update({"GSI": 55.0, "H_cut": 12.0, "z_ref": 0.0, "phi_b": 24.892,
              "k_override": 0.0, "E_override": 0.0, "mu": 0.85,
              "k_cap": 3.5, "u": 0.0})
    w = disagreement_window(q)
    if w["window"] is None:
        bad16.append(f"no window at k = {w['k']:.2f}")
    else:
        lo, hi = w["window"]
        if lo >= float(q["phi_b"]):
            bad16.append(f"window starts at {lo:.0f}, not below phi_b")
        for row in w["rows"]:
            if row["only_this_method"] and row["conventional"] > 1.0:
                bad16.append("flagged a dip the comparator also exceeds")
                break
    # a near-hydrostatic state cannot produce one
    w2 = disagreement_window(dict(q, k_override=1.02, k_cap=3.5))
    if w2["window"] is not None:
        bad16.append(f"window exists at k = {w2['k']:.2f}")
    if bad16:
        ok = False
        print(f"  FAIL T16 crossover window: {bad16[:3]}")
    elif verbose:
        lo, hi = w["window"]
        print(f"  PASS T16 criteria not ordered: window {lo:.0f}-{hi:.0f} deg "
              f"at k = {w['k']:.2f}")

    # T17  Strength-side invariants and per-regime determinism.
    #  (a) the effective normal stress that enters Barton and Choubey must
    #      be the same one in the denominator of M, or the two halves of
    #      the ratio describe different states;
    #  (b) a mobilised angle must be positive and finite or frankly NaN,
    #      never zero or negative, which would read as a very safe joint;
    #  (c) the cap must be recorded when it binds, not applied silently;
    #  (d) the Monte Carlo must reproduce the deterministic result at
    #      fixed inputs in every regime, not only the default one.
    bad17 = []
    q = dict(DEFAULTS)
    q.update({"GSI": 55.0, "z_ref": 60.0, "k_override": 0.0,
              "E_override": 0.0})
    ch = stress_chain(q); fp = friction_params(q)
    for s in q["sets"]:
        r = analyse_set(q, s, ch["sigma"], fp)
        rr = sk.resolve(ch["sigma"], s["dip"], s["dip_dir"], q["u"])
        if abs(rr["sigma_n_eff"] - r["sigma_n_eff"]) > 1e-12:
            bad17.append(f"{s['name']}: resolved and reported sigma_n differ")
        ph = phi_mob_at(r["sigma_n_eff"], fp, q["phi_cap"])
        ph = float(ph[0] if isinstance(ph, tuple) else ph)
        if abs(ph - r["phi_mob"]) > 1e-9:
            bad17.append(f"{s['name']}: phi_mob recomputed at the reported "
                         f"sigma_n does not match")
        if np.isfinite(r["M"]) and r["M"] > 0:
            implied = r["tau"] / (r["M"] * math.tan(r["phi_mob"] * D2R))
            if abs(implied - r["sigma_n_eff"]) > 1e-6 * max(1.0, implied):
                bad17.append(f"{s['name']}: the denominator of M is not the "
                             f"reported sigma_n")
    for sn in (1e-6, 1e-3, 0.5, 50.0, 500.0):
        ph, _val = phi_mob(np.array([sn]), 8.0, 100.0, 28.0, cap=70.0)
        v = float(ph[0])
        if not (np.isnan(v) or 0.0 < v <= 70.0 + 1e-9):
            bad17.append(f"phi_mob returned {v:.3f} at sigma_n = {sn:g}")
    # the cap must bind at very low normal stress and be visible
    ph_lo, _ = phi_mob(np.array([1e-9]), 20.0, 150.0, 30.0, cap=55.0)
    if abs(float(ph_lo[0]) - 55.0) > 1e-9:
        bad17.append("the friction cap did not bind where it must")
    for reg in ("NF", "SS", "RF"):
        g = dict(DEFAULTS)
        g.update({"regime": reg, "z_ref": 60.0, "k_override": 0.0,
                  "E_override": 0.0, "R": 0.3 if reg == "SS" else 0.5,
                  "mc_samples": 64, "mc_seed": 7})
        try:
            det = analyse_set(g, g["sets"][0],
                              stress_chain(g)["sigma"], friction_params(g))
            mc = monte_carlo(dict(g, mc_spread=0.0), which_set=0,
                             n=32, seed=7)
            if mc["n_used"] == 0:
                bad17.append(f"{reg}: every Monte Carlo sample discarded")
        except Exception as exc:
            bad17.append(f"{reg}: {type(exc).__name__} {exc}")
    if bad17:
        ok = False
        print(f"  FAIL T17 strength/regime invariants: {bad17[:3]}")
    elif verbose:
        print("  PASS T17 one sigma_n through Barton and M, phi_mob bounded, "
              "all three regimes run")

    # T18  Synthetic normal-faulting stress sweep with a low-plunge pair.
    try:
        fixture = dict(DEFAULTS, regime="NF", mu=.85, R=.5, k_cap=3.5,
                       psi_f=60., alpha_f=10., phi_b=24.89, H_cut=15.,
                       r_wet=55.2, R_dry=55.8, L_n=.5, L_0=.15, z_ref=30.,
                       do_mc=False, do_sens=False, u=0., sets=[
            dict(name="J1", dip=65.92665535, dip_dir=104.21746447, JRC=6.),
            dict(name="J2", dip=83.07506886, dip_dir=114.60081359, JRC=9.),
            dict(name="J3", dip=48., dip_dir=350., JRC=7.)])
        geom = []
        for kval in (.410388, 1.):
            q = dict(fixture, k_override=kval)
            result = analyse(q)
            planes = {j["name"]: analyse_set(q, j, result["stress"]["sigma"],
                      friction_params(dict(q, JRC0=j["JRC"]))) for j in q["sets"]}
            avg = np.nanmean([p["phi_mob"] for p in planes.values()])
            pairs = {w["pair"]: w for w in result["wedges"] if w["slides"]}
            assert q["phi_b"] < pairs["J1 x J2"]["plunge"] < avg
            geom.append({key: (w["plunge"], w["trend"]) for key, w in pairs.items()})
            for key, w in pairs.items():
                for side, name in zip("AB", key.split(" x ")):
                    pl = planes[name]
                    assert abs(w["M_"+side] - pl["M"]) <= 1e-12
                    assert w["valid_"+side] == bool(pl["valid"])
                    assert abs(w["tau_along_L_"+side]) <= pl["tau"] + 1e-12
                    if kval == 1.:
                        assert w["M_"+side] == 0.
        assert geom[0].keys() == geom[1].keys()
        for key in geom[0]:
            np.testing.assert_allclose(geom[0][key], geom[1][key], atol=1e-12, rtol=0)
    except Exception as exc:
        ok = False
        print(f"  FAIL T18 wedge diagnostics: {exc!r}")
    else:
        if verbose:
            print("  PASS T18 wedge geometry, basic friction, per-plane M, projection and isotropy")

    print("\n  ALL TESTS PASSED\n" if ok else "\n  *** FAILED ***\n")
    return ok


# The self tests do NOT run here.  This point is barely a quarter of the way
# through the file, so running them here only ever worked by accident: the
# kernel tests reach forward into make_ambient_model, which now bounds k
# through clamp_k, and clamp_k is defined several hundred lines below.  Run
# as a script the file crashed with NameError: name 'clamp_k' is not defined
# before printing a single result.  Imported it never ran at all, because
# __name__ is then the module name, which is why the fault stayed hidden
# through every test here -- the tests were importing the module.
#
# The call now lives at the foot of the file, where every name it needs
# exists.  Nothing is lost: the tests still run before any analysis.


# =====================================================================
#  sika_core.py
# =====================================================================

D2R = np.pi / 180.0
VERSION = "7"

# ----------------------------------------------------------------- defaults
# These reproduce the worked example of Chapter 3 exactly.  Any change to the
# values below changes the regression test in test_sika.py.
DEFAULTS = {
    "toppling_geometry": {},
    "project_name": "Worked example — Himalayan highway cut",
    "analyst": "",
    "notes": "Phyllite, reverse-faulting regime. Illustrative values.",

    # --- site and geometry
    "gamma": 25.0,          # unit weight, kN/m3
    "H_cut": 15.0,          # cut height, m
    "psi_f": 70.0,          # face dip, deg
    "alpha_f": 150.0,       # face dip direction, deg
    "beta": 35.0,           # pre-excavation hillside angle, deg
    "z_ref": 0.0,           # 0 = depth_multiple x H_cut;
                            # a positive value overrides it
    "depth_multiple": 2.0,  # z_ref = depth_multiple x H_cut
                            # kept equal to DEPTH_MULTIPLE;
                            # T13 fails if the two diverge

    # --- rock mass
    "GSI": 55.0,
    "D": 0.0,               # disturbance factor; 0 for the ambient field
    "nu": 0.25,
    "E_override": 0.0,      # >0 overrides the Hoek-Diederichs estimate, GPa

    # --- stress
    "regime": "RF",         # NF | SS | RF
    "R": 0.5,               # stress ratio
    "alpha_H": 20.0,        # azimuth of S_Hmax, deg
    # Disturbance of the REGIONAL rock mass, which is what the ambient
    # tensor is built from.  This is not the same quantity as D.  D
    # describes the blast-damaged skin of an excavated face, a few metres
    # thick; the tensor is evaluated at two cut heights in rock the blast
    # never reached, so the near-face value has no business modifying it.
    # The two were a single parameter in earlier versions, which let a
    # blasting assumption propagate into the regional stress estimate.
    # Set this above zero only for a mass disturbed at depth - an old
    # working, a fault damage zone - and say so in the report.
    "D_regional": 0.0,
    # Demonstration default, not a site measurement or a preferred manuscript scenario.
    "mu": 0.85,             # crustal fault friction coefficient
    # Numerical ceiling independent of the regime-specific frictional bound.
    "k_cap": 3.5,
    "sigma_ci": 0.0,     # intact UCS, MPa; 0 means take it from R_dry
    "mi": 10.0,          # Hoek-Brown intact constant, for the cohesion
    "k_override": 0.0,      # >0 uses a measured k instead of Sheorey (1994)

    # --- water
    "u": 0.0,               # pore pressure on the discontinuity, MPa

    # --- friction
    "phi_b": 30.0,
    "r_wet": 32.0,
    "R_dry": 45.0,
    "JRC0": 8.0,
    "L_n": 0.5,
    "L_0": 0.1,
    "phi_cap": 70.0,

    # --- kinematics
    "lateral": 20.0,        # lateral limit for planar sliding, deg
    "soft": 5.0,            # softening width of the graded test, deg
    "scan_trend": 150.0,    # scanline trend for the Terzaghi weight, deg
    "scan_plunge": 0.0,

    # --- joint sets
    "sets": [
        {"name": "S1 foliation", "dip": 42.0, "dip_dir": 158.0},
        # NB: write bearings without a leading zero.  "065.0" happens to be
        # legal (the leading-zero ban applies to integers only), but "065"
        # is a SyntaxError, so the three-digit field convention is a trap
        # here.  Use 65.0, not 065.0.
        {"name": "J1", "dip": 75.0, "dip_dir": 65.0},
        {"name": "J2", "dip": 68.0, "dip_dir": 250.0},
    ],

    # --- run options
    "grid_step": 2.0,       # orientation sweep step, deg
    "do_mc": True,
    "mc_samples": 20000,
    "mc_seed": 20261118,
    "do_sens": True,
}


REGIME_NAME = {"NF": "Normal faulting", "SS": "Strike-slip",
               "RF": "Reverse (thrust) faulting"}


# --------------------------------------------------------------- validation
class InputError(ValueError):
    """Raised when an input cannot produce a meaningful analysis."""


def validate(p):
    """Check the inputs and return a list of warning strings.

    Raises InputError for values that make the analysis impossible.  Returns
    warnings for values that are legal but questionable.
    """
    p = resolve_anchor(p)
    w = []

    def need(cond, msg):
        if not cond:
            raise InputError(msg)

    need(all(np.isfinite(v) for v in p.values() if isinstance(v, (int,float))), "Nonfinite numeric input")
    need(p["u"] >= 0 and p["E_override"] >= 0 and p["k_override"] >= 0, "Negative pressure or override")
    need(p["k_cap"] > 0 and p["mc_samples"] > 0, "Invalid cap or sample count")
    need(p["gamma"] > 0, "Unit weight must be greater than zero.")
    # Zero is the sentinel for "set it by the depth rule of Section 2.4",
    # resolve_anchor() replaces with a positive depth before anything uses
    # it, so only a negative value is an error here.
    need(p["z_ref"] >= 0, "Reference depth cannot be negative.")
    need(p["H_cut"] > 0, "Cut height must be greater than zero.")
    need(0 < p["GSI"] <= 100, "GSI must lie between 0 and 100.")
    need(0 <= p["D"] <= 1,
         "The near-face disturbance factor must lie between 0 and 1.")
    need(0 <= float(p.get("D_regional", 0.0)) <= 1,
         "The regional disturbance factor must lie between 0 and 1.")
    need(0 < p["nu"] < 0.5, "Poisson's ratio must lie between 0 and 0.5.")
    need(0 <= p["R"] <= 1, "The stress ratio R must lie between 0 and 1.")
    need(p["regime"] in ("NF", "SS", "RF"), "Unknown faulting regime.")
    need(p["mu"] > 0, "The fault friction coefficient must be positive.")
    need(0 <= p["psi_f"] <= 90, "Face dip must lie between 0 and 90 degrees.")
    need(0 <= p["beta"] < 90, "Hillside angle must lie between 0 and 90 degrees.")
    need(0 <= p["JRC0"] <= 20, "JRC must lie between 0 and 20.")
    need(p["L_n"] > 0 and p["L_0"] > 0, "Block and reference lengths must be positive.")
    need(0 < p["phi_b"] < 90, "The basic friction angle must be greater than 0 and less than 90 degrees.")
    need(p["R_dry"] > 0, "The dry Schmidt rebound must be greater than zero.")
    need(p["r_wet"] > 0, "The wet joint-wall rebound must be greater than zero.")
    need(0 < p["phi_cap"] < 90, "The friction angle cap must be greater than 0 and less than 90 degrees.")
    # Barton's residual angle is phi_r = (phi_b - 20) + 20 r/R, which goes
    # negative for a low basic angle on a badly weathered wall -- phi_b 24
    # with r/R = 0.15 gives -1 degree.  A negative friction angle is not a
    # weak joint, it is an input error, and left unchecked it produced a
    # positive-looking phi_mob because the roughness term swamped it.
    _phi_r = (p["phi_b"] - 20.0) + 20.0 * (p["r_wet"] / p["R_dry"])
    need(_phi_r > 0,
         f"The residual friction angle works out at {_phi_r:.2f} degrees, "
         f"which is not physical. Barton's phi_r = (phi_b - 20) + 20 r/R "
         f"turns negative when a low basic angle ({p['phi_b']:.1f}) is "
         f"combined with a heavily weathered wall (r/R = "
         f"{p['r_wet']/p['R_dry']:.2f}). Check the tilt test and both "
         f"Schmidt rebound values.")
    if _phi_r < 5.0:
        w.append(f"The residual friction angle is only {_phi_r:.2f} degrees. "
                 f"Barton's correlation was not calibrated that low; treat "
                 f"the mobilised angles as indicative.")
    need(len(p["sets"]) > 0, "At least one discontinuity set is required.")
    need(len({s["name"] for s in p["sets"]}) == len(p["sets"]), "Duplicate set names")
    for s in p["sets"]:
        need(0 <= s.get("JRC", s.get("JRC0",p["JRC0"])) <= 20, "Invalid set JRC")
        need(0 <= s["dip_dir"] <= 360, "Invalid dip direction")
        need(0 <= s["dip"] <= 90,
             f"Set '{s['name']}': dip must lie between 0 and 90 degrees.")

    if float(p.get("D_regional", 0.0)) > 0:
        w.append(
            f"The REGIONAL disturbance factor is {p['D_regional']:.2f}. It "
            "lowers the rock-mass modulus and so Sheorey's stress ratio, and "
            "it is the only disturbance term that reaches the ambient "
            "tensor. Use it only for a mass genuinely disturbed at the "
            "evaluation depth - an old working, a fault damage zone - and "
            "state the reason. For blast damage at the face, leave it at "
            "zero and use D.")
    if p["D"] > 0:
        w.append(
            "The near-face disturbance factor D is above zero. It describes "
            "the blast-damaged skin of the cut and does NOT enter the "
            "ambient regional tensor, which is evaluated well behind that "
            "skin; it is carried for the rock-mass strength estimates only. "
            "If the intention was to disturb the regional mass, set "
            "D_regional instead.")
    if p["JRC0"] > 20:
        w.append("JRC above 20 is outside the Barton scale.")
    if p["r_wet"] > p["R_dry"]:
        w.append("The wet joint-wall rebound exceeds the dry sawn rebound, "
                 "which gives a residual angle above the basic angle.")
    if p["u"] < 0:
        w.append("Negative pore pressure (suction) is being applied.")
    if p["z_ref"] < 5:
        w.append("A reference depth below 5 m sits where Sheorey's relation "
                 "is least reliable; the frictional cap will govern.")
    if p["beta"] >= p["psi_f"]:
        w.append(
            f"The hillside angle ({p['beta']:.1f} deg) is not less than the "
            f"face dip ({p['psi_f']:.1f} deg), so the cut would stand above "
            f"the ground it is cut into, so the geometry as entered does "
            f"not describe an excavation. No stress quantity is affected: "
            f"the ambient regional tensor does not involve the hillside "
            f"angle at all. What the inconsistency touches is the kinematic "
            f"screen, which is evaluated against the face dip. Most often "
            f"this "
            f"means the recorded angle is the slope ABOVE the crest rather "
            f"than the surface the excavation replaced.")

    # ---- regime and k must agree.  k = (S_Hmax + S_hmin) / 2 S_v, so the
    # Andersonian ordering alone fixes which side of unity k must fall on:
    # normal faulting puts S_v = S_1 and therefore needs k <= 1, reverse
    # faulting puts S_v = S_3 and needs k >= 1, and strike-slip puts S_v = S_2
    # and pins k close to 1 (exactly 1 when R = 0.5).  This is the commonest
    # reason an otherwise sensible set of inputs is rejected, so say it plainly
    # rather than leaving the user with an ordering error.
    k_ov = float(p.get("k_override", 0.0) or 0.0)
    need(k_ov >= 0, "The k override cannot be negative.")
    if k_ov > 0:
        kk = min(k_ov, p["k_cap"])
        w.append(f"Sheorey's relation is bypassed: k is fixed at the supplied "
                 f"value of {k_ov:.3f} at the reference depth. GSI then has "
                 f"no influence on this ambient stress ratio; the same regime and friction constraints apply.")
    else:
        _Dr = float(p.get("D_regional", 0.0))     # regional, not near-face
        E_rm = (100000.0 * (1 - _Dr / 2.0) /
                (1.0 + math.exp((75 + 25 * _Dr - p["GSI"]) / 11.0)))
        E_hv = p["E_override"] if p["E_override"] > 0 else E_rm / 1000.0
        kk = min(sk.sheorey_k(E_hv, p["z_ref"]), p["k_cap"])
    reg,R=p['regime'],p['R']
    lo,hi=admissible_k(R,reg,p['mu']);hi=min(hi,p['k_cap'])
    adopted=clamp_k(kk,R,reg,p['mu'],p['k_cap'])[0]
    if kk<lo or kk>hi:
        w.append(f"Requested/raw k={kk:.3f} is outside the prescribed band [{lo:.3f},{hi:.3f}]; constrained k={adopted:.3f}.")
    if adopted==1:
        w.append("The prescribed partition returns the isotropic limiting member; no directional ambient shear discrimination is possible. This is not evidence of stability.")
    if reg=='SS' and abs(R-.5)<1e-9:
        w.append("SS at R=0.5 is underdetermined; the isotropic member is returned, not an inferred stress state.")
    return w


def k_equiv_Eh(k, z):
    """Stiffness that makes Sheorey's relation return k at depth z.

    Inverts k = 0.25 + 7 E_h (0.001 + 1/z).  Used when a measured k is
    supplied: it lets the override set the value at the reference depth
    while the physically necessary rise of k towards the surface is kept.
    Sheorey's relation has a floor of 0.25 as z grows, so an override at or
    below 0.25 cannot be represented and returns zero, which holds k flat.
    """
    return max((float(k) - 0.25) / (7.0 * (0.001 + 1.0 / float(z))), 0.0)


DEPTH_MULTIPLE = 2.0       # z_ref = DEPTH_MULTIPLE * H_cut


def sheorey_band(p):
    """Depth interval over which Sheorey's raw ratio is admissible.

    Retained for one purpose only: its upper edge is the depth at which
    the ratio falls to unity, which is where the method stops working.
    """
    D = float(p.get("D_regional", 0.0))      # NOT the near-face D
    E_rm = (100000.0 * (1 - D / 2.0)
            / (1.0 + math.exp((75 + 25 * D - float(p["GSI"])) / 11.0)))
    E_h = (float(p["E_override"]) if float(p.get("E_override", 0.0)) > 0
           else E_rm / 1000.0)
    k_lo, k_hi = admissible_k(p["R"], p["regime"], p["mu"])
    k_hi = min(float(k_hi), float(p["k_cap"]))

    def crossing(k_target):
        den = k_target - 0.25 - 0.007 * E_h
        return 7.0 * E_h / den if den > 1e-12 else float("inf")

    return crossing(k_hi), crossing(max(float(k_lo), 1.0)), E_h


def hydrostatic_limit(p):
    """Depth, and multiple of cut height, at which the ambient state goes
    hydrostatic and the method stops discriminating between planes."""
    _z_q, z_1, _E_h = sheorey_band(p)
    H = float(p["H_cut"])
    return z_1, (z_1 / H if H > 0 else float("inf"))


def reference_depth(p):
    """Baseline reference depth exactly 2H; no clipping."""
    return float(p.get("depth_multiple", DEPTH_MULTIPLE)) * float(p["H_cut"]), None

def resolve_anchor(p):
    """Fill p['z_ref'] from the rule unless the caller supplied one.

    A depth that came from the rule and a depth the user entered are not
    the same kind of quantity, and the difference is recorded rather than
    left implicit: z_ref_from_rule says which it was, and z_ref_clip
    names the bound that moved it, if one did.  Nothing in the code
    switches between the two silently - a positive z_ref always wins and
    is always reported as supplied.
    """
    q = dict(p)
    z = q.get("z_ref", None)
    if z is not None and float(z) < 0:
        raise InputError("Negative reference depth")
    if z is None or float(z) == 0:
        z, clip = reference_depth(q)
        q["z_ref"] = float(z)
        q["z_ref_from_rule"] = True
        q["z_ref_clip"] = clip
    else:
        q["z_ref"] = float(z)
        q["z_ref_from_rule"] = False
        q["z_ref_clip"] = None
    return q


def kinematic_angle_screen(p, angles=None):
    """Which sets daylight at each candidate face angle, and what each
    one's mobilisation ratio is.

    The ambient regional tensor of Section 2.3 is evaluated once, at the
    reference depth, and is not modified by the excavation.  It therefore
    contains no face angle, and the mobilisation ratio of a set is a
    fixed property of that set, the rock mass and the depth.  What the
    face angle changes is only which sets are kinematically free to
    slide.

    This routine deliberately returns no admissible cut angle.  An angle
    derived from these ratios would be a stress-based design value, and
    the formulation does not support one: the stress here is the field
    before excavation, unmodified, and nothing in it responds to how
    steeply the face is cut.  The kinematic threshold - the angle at
    which a given set first daylights - is a geometric result and is
    reported as such.
    """
    q = resolve_anchor(p)
    ch = stress_chain(q)
    fp = friction_params(q)
    per = {}
    for s in q["sets"]:
        fp = friction_params(dict(q,JRC0=s.get("JRC",s.get("JRC0",q["JRC0"]))))
        r = sk.resolve(ch["sigma"], s["dip"], s["dip_dir"], q["u"])
        sne = r["sigma_n_eff"]
        if sne <= 0:
            per[s["name"]] = dict(sigma_n_eff=sne, tau=r["tau"],
                                  phi_mob=float("nan"), M=float("nan"),
                                  in_window=False, ratio=float("nan"))
            continue
        ph = phi_mob_at(sne, fp, q["phi_cap"])
        ph = float(ph[0] if isinstance(ph, tuple) else ph)
        ratio = sne / fp["JCS_n"]
        per[s["name"]] = dict(
            sigma_n_eff=sne, tau=r["tau"], phi_mob=ph,
            M=r["tau"] / (sne * math.tan(ph * D2R)),
            in_window=0.01 < ratio < 0.30, ratio=ratio)
    if angles is None:
        angles = [float(a) for a in range(30, 91, 5)]
    rows = []
    for a in angles:
        day, K_of = [], {}
        for s in q["sets"]:
            K = float(sk.K_planar(s["dip"], s["dip_dir"], float(a),
                                  q["alpha_f"], q["lateral"], q["soft"]))
            K_of[s["name"]] = K
            da = abs((s["dip_dir"]-q["alpha_f"]+180)%360-180)
            app = np.degrees(np.arctan2(np.sin(a*D2R)*max(0,np.cos(da*D2R)),np.cos(a*D2R)))
            if da < q["lateral"]-1e-9 and s["dip"] < app-1e-9:
                day.append(s["name"])
        usable = [n for n in day if per[n]["in_window"] and np.isfinite(per[n]["M"])]
        gov = max(usable, key=lambda n: per[n]["M"]) if usable else None
        rows.append(dict(psi_f=float(a), daylighting=day, K=K_of,
                         governing=gov,
                         M=(per[gov]["M"] if gov else 0.0),
                         SKI=(100.0 * K_of[gov] * min(per[gov]["M"], SKI_M_CAP)
                              / SKI_M_CAP
                              if gov else 0.0)))
    # the angle at which each set first becomes kinematically free
    onset = {}
    for s in q["sets"]:
        first = None
        for a in sorted(angles):
            da = abs((s["dip_dir"]-q["alpha_f"]+180)%360-180)
            app = np.degrees(np.arctan2(np.sin(a*D2R)*max(0,np.cos(da*D2R)),np.cos(a*D2R)))
            if da < q["lateral"]-1e-9 and s["dip"] < app-1e-9:
                first = float(a)
                break
        onset[s["name"]] = first
    return dict(rows=rows, per_set=per, kinematic_onset=onset,
                z_ref=q["z_ref"], sigma=ch["sigma"])


def disagreement_window(p, dip_dir=None, dips=None):
    """Dips at which this method marks a surface vulnerable and the
    conventional criterion does not.

    The conventional test admits only self-weight, so it cannot call a
    plane unstable when the plane dips less than the basic friction
    angle, whatever stress acts on it.  A strong horizontal field is
    under no such restriction.  Where the stress ratio is large enough,
    there is a band of shallow dips over which M exceeds unity while the
    comparator tan(psi)/tan(phi_b) does not.

    Returns every dip tested with both measures and the sign of the
    disagreement, so the claim in Section 4.4 can be reproduced rather
    than taken on trust.  dip_dir defaults to the azimuth of maximum
    horizontal compression, where the effect is strongest.
    """
    q = resolve_anchor(p)
    ch = stress_chain(q)
    fp = friction_params(q)
    dd = float(q["alpha_H"] if dip_dir is None else dip_dir)
    if dips is None:
        dips = [float(a) for a in range(5, 70)]
    rows, window = [], []
    for psi in dips:
        r = sk.resolve(ch["sigma"], psi, dd, q["u"])
        sne = r["sigma_n_eff"]
        if sne <= 0:
            continue
        ph = phi_mob_at(sne, fp, q["phi_cap"])
        ph = float(ph[0] if isinstance(ph, tuple) else ph)
        M = r["tau"] / (sne * math.tan(ph * D2R))
        C = math.tan(psi * D2R) / math.tan(float(q["phi_b"]) * D2R)
        only_here = M > 1.0 >= C
        rows.append(dict(dip=psi, sigma_n_eff=sne, phi_mob=ph, M=M,
                         conventional=C, only_this_method=only_here))
        if only_here:
            window.append(psi)
    return dict(rows=rows, dip_dir=dd, k=ch["k"],
                window=(min(window), max(window)) if window else None)


def barton_coverage(p, multiples=(1.5,2.0,2.5,3.0,3.5)):
    """Applicability coverage at prescribed depth scenarios, not depth selection."""
    out=[]
    for m in multiples:
        q=resolve_anchor(dict(p,z_ref=float(m)*p['H_cut']))
        ch=stress_chain(q)
        rows=[analyse_set(q,j,ch['sigma'],friction_params(dict(q,JRC0=j.get('JRC',j.get('JRC0',q['JRC0']))))) for j in q['sets']]
        inside=sum(r['valid'] for r in rows)
        out.append(dict(multiple=float(m),z_ref=q['z_ref'],hydrostatic=ch['SH']==ch['Sh']==ch['Sv'],inside=inside,total=len(rows),fraction=inside/max(1,len(rows))))
    z1,mult=hydrostatic_limit(p)
    return dict(rows=out,z_hydrostatic=z1,multiple_hydrostatic=mult)


def regime_scenarios(p, which_set=0):
    """NF, SS and RF run as separate categorical cases.

    The stress regime is not a quantity with a distribution over it, so
    it does not belong among the Monte Carlo variables.  It is a choice
    between three different states of the crust, and the honest treatment
    is three analyses reported side by side.
    """
    out = []
    for regime in ("NF", "SS", "RF"):
        q = dict(p); q["regime"] = regime
        try:
            qq = resolve_anchor(q)
            ch = stress_chain(qq)
            rows=[]
            for j in qq['sets']:
                r=analyse_set(qq,j,ch['sigma'],friction_params(dict(qq,JRC0=j.get('JRC',j.get('JRC0',qq['JRC0'])))))
                rows.append(dict(name=j['name'],sigma_n_eff=r['sigma_n_eff'],tau=r['tau'],phi_mob=r['phi_mob'],M=r['M'],valid=r['valid']))
            out.append(dict(regime=regime, ok=True, k=ch["k"],
                            admissible=ch["admissible"], sets=rows))
        except Exception as exc:
            out.append(dict(regime=regime, ok=False, error=str(exc)))
    return out


def stress_chain(p):
    """Stages 1a to 1e: from unit weight and GSI to the ambient tensor.

    A z_ref of zero means "use the depth rule of Section 2.4"; it is resolved
    here so that every entry point behaves the same, whether the caller
    came through analyse() or reached this function directly.
    """
    if float(p.get("z_ref", 0.0) or 0.0) <= 0.0:
        p = resolve_anchor(p)
    out = {}
    gamma, z = p["gamma"], p["z_ref"]

    # 1a  vertical stress
    Sv = gamma * z / 1000.0

    # 1b  rock-mass modulus and the horizontal stress ratio.  The modulus
    # here is that of the REGIONAL mass carrying the ambient field, so it
    # takes D_regional and not the near-face blast disturbance D.
    D = float(p.get("D_regional", 0.0))
    E_rm = 100000.0 * (1 - D / 2.0) / (1.0 + np.exp((75 + 25 * D - p["GSI"]) / 11.0))
    E_h = p["E_override"] if p["E_override"] > 0 else E_rm / 1000.0

    # Sheorey's relation is a global average with no tectonic input.  Where
    # the site has measured stress, k_override replaces it.  The override is
    # read as the value AT the reference depth; the depth trend is preserved
    # by carrying the equivalent stiffness that reproduces it, so the finite
    # element relaxation still sees k rising towards the surface.
    k_ov = float(p.get("k_override", 0.0) or 0.0)
    if k_ov > 0:
        k_raw = k_ov
        E_h_k = k_equiv_Eh(k_ov, z)
    else:
        k_raw = sk.sheorey_k(E_h, z)
        E_h_k = E_h
    # Bounded as Section 2.3.3 requires: Sibson's ceiling, the
    # Andersonian floor for the declared regime, then the user's k_cap.
    k, capped, floored = clamp_k(k_raw, p["R"], p["regime"], p["mu"],
                                 p["k_cap"])
    k_lo_adm, k_hi_adm = admissible_k(p["R"], p["regime"], p["mu"])
    k_bound = min(float(p["k_cap"]), k_hi_adm)
    # depth at which the cap stops binding
    denom = k_bound - 0.25 - 7 * E_h_k * 0.001
    z_cap = (7 * E_h_k / denom) if denom > 0 else float("inf")
    dkdz = -7 * E_h_k / z ** 2

    # 1c  divide the horizontal stress
    try:
        SH, Sh = sk.split_horizontal(Sv, k, p["R"], p["regime"])
        split_ok, split_msg = True, ""
    except ValueError as exc:
        raise ValueError(f"Invalid stress partition: {exc}") from exc

    # 1d  frictional admissibility
    q = sk.frictional_limit(p["mu"])
    phi_f = math.degrees(math.atan(p["mu"]))
    beta_opt = 45.0 - phi_f / 2.0
    trip = sorted([SH, Sh, Sv], reverse=True)
    s1, s2, s3 = trip
    ratio = s1 / s3 if s3 > 0 else float("inf")
    admissible = ratio <= q + 1e-12 * max(1.0, q)
    utilisation = 100.0 * ratio / q if np.isfinite(ratio) else float("inf")
    # the friction coefficient this state would need
    if np.isfinite(ratio) and ratio > 1:
        wq = math.sqrt(ratio)
        mu_needed = (wq * wq - 1) / (2 * wq)
    else:
        mu_needed = 0.0

    # 1e  assemble.  Built from SH and Sh directly rather than by calling
    # the kernel again, so that an inconsistent regime degrades to a reported
    # fallback instead of raising a second time.
    a = p["alpha_H"] * D2R
    sa, ca = math.sin(a), math.cos(a)
    sigma = np.zeros((3, 3))
    sigma[0, 0] = SH * sa * sa + Sh * ca * ca
    sigma[1, 1] = SH * ca * ca + Sh * sa * sa
    sigma[0, 1] = sigma[1, 0] = (SH - Sh) * sa * ca
    sigma[2, 2] = Sv
    if SH == Sh == Sv:
        sigma = np.eye(3) * Sv

    I1 = float(np.trace(sigma))
    I2 = float(0.5 * (I1 ** 2 - np.trace(sigma @ sigma)))
    I3 = float(np.linalg.det(sigma))
    mean = I1 / 3.0
    dev = sigma - mean * np.eye(3)
    J2 = float(0.5 * np.sum(dev * dev))
    vm = float(np.sqrt(3 * J2))
    evals, evecs = np.linalg.eigh(sigma)
    order = np.argsort(evals)[::-1]
    evals, evecs = evals[order], evecs[:, order]
    pr = []
    for i in range(3):
        v = evecs[:, i]
        if v[2] > 0:
            v = -v
        trend = math.degrees(math.atan2(v[0], v[1])) % 360.0
        plunge = math.degrees(math.asin(max(-1.0, min(1.0, -v[2]))))
        pr.append({"magnitude": float(evals[i]), "trend": trend,
                   "plunge": plunge})

    out.update(dict(
        Sv=Sv, E_rm=E_rm, E_h=E_h, k_raw=k_raw, k=k, k_capped=capped,
        k_floored=floored, k_lo_adm=k_lo_adm, k_hi_adm=k_hi_adm,
        k_bound=k_bound, k_override=k_ov, E_h_k=E_h_k,
        z_cap=z_cap, dkdz=dkdz, SH=SH, Sh=Sh, split_ok=split_ok,
        split_msg=split_msg, q_limit=q, phi_f=phi_f, beta_opt=beta_opt,
        sigma1=s1, sigma2=s2, sigma3=s3, adm_ratio=ratio,
        admissible=admissible, utilisation=utilisation, mu_needed=mu_needed,
        sigma=sigma, I1=I1, I2=I2, I3=I3, mean_stress=mean, J2=J2,
        von_mises=vm, principals=pr,
        locked_in=7 * E_h_k * gamma / 1000.0,
        screening_N=7 * E_h_k / p["H_cut"],
    ))
    return out


# ---------------------------------------------------------- friction branch
def friction_params(p):
    phi_r = sk.phi_r_from_schmidt(p["phi_b"], p["r_wet"], p["R_dry"])
    JCS0 = sk.JCS_from_schmidt(p["gamma"], p["R_dry"])
    JRCn, JCSn = sk.scale_correct(p["JRC0"], JCS0, p["L_n"], p["L_0"])
    # the stress at which the cap binds, and at which friction reaches phi_r
    if JRCn > 0:
        s_cap = JCSn * 10.0 ** (-(p["phi_cap"] - phi_r) / JRCn)
    else:
        s_cap = 0.0
    return dict(phi_r=phi_r, JCS0=JCS0, JRC_n=JRCn, JCS_n=JCSn,
                valid_lo=0.01 * JCSn, valid_hi=0.30 * JCSn,
                s_residual=JCSn, s_cap=s_cap,
                decade_cost=JRCn,
                scale_ratio=p["L_n"] / p["L_0"],
                jrc_exp=-0.02 * p["JRC0"], jcs_exp=-0.03 * p["JRC0"])


def phi_mob_at(sne, fp, cap=70.0):
    """Mobilised friction angle at one effective normal stress."""
    if sne <= 0:
        return float("nan")
    return float(sk.phi_mob(sne, fp["JRC_n"], fp["JCS_n"], fp["phi_r"], cap)[0])


# ------------------------------------------------------- one discontinuity
def applicability_margin(ratio):
    """Supplementary diagnostic only; does not modify strict applicability."""
    if not np.isfinite(ratio) or ratio <= 0: return "nonpositive/undefined"
    if ratio < .008: return "lower extrapolation"
    if ratio <= .01: return "marginal extrapolation"
    if ratio <= .012: return "marginal within"
    if ratio < .30: return "within"
    return "upper extrapolation"


def critical_gsi_nf(p):
    """GSI where raw Sheorey k=1 for fixed depth, no modulus override."""
    p = resolve_anchor(p)
    if p.get("E_override",0)>0 or p.get("k_override",0)>0: return float("nan")
    E = .75/(7*(.001+1/p["z_ref"]))
    D = p.get("D_regional",0)
    limit = 100*(1-D/2)
    if E>=limit: return float("inf")
    return 75+25*D-11*np.log(limit/E-1)


def nf_band(p, R=None, mu=None, steps=2001):
    """Full admissible k interval at fixed R, azimuth, depth and strength.
    This is not a sweep over every possible NF tensor. Returns arrays per set.
    """
    p=resolve_anchor(p)
    R=p["R"] if R is None else R
    mu=p["mu"] if mu is None else mu
    lo,hi=admissible_k(R,"NF",mu)
    ks=np.linspace(lo,min(hi,p["k_cap"]),steps)
    Sv=p["gamma"]*p["z_ref"]/1000
    SH,Sh=split_horizontal_array(Sv,ks,R,"NF")
    H=np.radians(p["alpha_H"])
    out=[]
    for j in p["sets"]:
        q=dict(p,JRC0=j.get("JRC",j.get("JRC0",p["JRC0"])))
        fp=friction_params(q)
        dip,delta=np.radians([j["dip"],j["dip_dir"]-p["alpha_H"]])
        A=SH*np.cos(delta)**2+Sh*np.sin(delta)**2
        sn=A*np.sin(dip)**2+Sv*np.cos(dip)**2-p["u"]
        td=(A-Sv)*np.sin(dip)*np.cos(dip)
        ts=(Sh-SH)*np.sin(dip)*np.sin(delta)*np.cos(delta)
        tau=np.hypot(td,ts)
        sn=np.where(ks==1,Sv-p["u"],sn);tau=np.where(ks==1,0,tau)
        M,phi,valid=M_ratio(tau,sn,fp["JRC_n"],fp["JCS_n"],fp["phi_r"],p["phi_cap"])
        out.append(dict(set=j["name"],k=ks,M=M,valid=valid,ratio=sn/fp["JCS_n"]))
    return out


def analyse_set(p, s, sigma, fp, label_sigma="ambient"):
    """Everything the interface reports for a single discontinuity set."""
    dip, ddir = s["dip"], s["dip_dir"]
    n = sk.normal_vector(dip, ddir)
    t = sigma @ n
    res = sk.resolve(sigma, dip, ddir, p["u"])
    sn, sne, tau = res["sigma_n"], res["sigma_n_eff"], res["tau"]

    tensile = sne <= 0
    if tensile:
        phi = float("nan")
        M = float("nan")
        strength = 0.0
        valid = False
    else:
        phi = phi_mob_at(sne, fp, p["phi_cap"])
        strength = sne * math.tan(phi * D2R)
        M = tau / strength if strength > 0 else float("nan")
        ratio = sne / fp["JCS_n"]
        valid = 0.01 < ratio < 0.30

    # kinematics
    K_pl = float(sk.K_planar(dip, ddir, p["psi_f"], p["alpha_f"],
                             p["lateral"], p["soft"]))
    try:
        K_to = float(sk.K_topple(dip, ddir, p["psi_f"], p["alpha_f"],
                                 p["phi_b"],
                                 30.0, p["soft"]))
    except Exception:
        K_to = float("nan")
    K = max(K_pl, 0.0)
    ski = float(sk.SKI(K, min(M, SKI_M_CAP))) if np.isfinite(M) else float("nan")
    # No ambient M-based toppling score: rotation/bending require local mechanics.
    quad = sk.quadrant(K, M) if np.isfinite(M) and valid else ("nonpositive effective normal stress" if tensile else "indeterminate")
    # terzaghi_weight returns (W, alpha); unpack it.  Wrapping the tuple in
    # float() raised, and a bare except turned that into a silent NaN, so the
    # scanline weight was never reported.  Keep both values: alpha is what
    # tells the user whether the scanline is badly oriented for this set.
    try:
        W, W_alpha = sk.terzaghi_weight(dip, ddir, p["scan_trend"],
                                        p["scan_plunge"])
        W, W_alpha = float(W), float(W_alpha)
    except Exception:
        W = W_alpha = float("nan")

    # conventional comparison: gravity only, fixed friction angle
    sigma_g = np.diag([0.0, 0.0, p["gamma"] * p["z_ref"] / 1000.0])
    rg = sk.resolve(sigma_g, dip, ddir, 0.0)
    M_conv = (rg["tau"] / (rg["sigma_n"] * math.tan(p["phi_b"] * D2R))
              if rg["sigma_n"] > 0 else float("inf"))

    phi_req = math.degrees(math.atan(tau / sne)) if sne > 0 else float("nan")

    return dict(
        name=s["name"], dip=dip, dip_dir=ddir, source=label_sigma,
        n=n, traction=t, signed_shear_traction=res["signed_shear_traction"], t_mag=float(np.linalg.norm(t)),
        sigma_n=sn, sigma_n_eff=sne, tau=tau, Ts=res["Ts"],
        slip_trend=res["slip_trend"], slip_plunge=res["slip_plunge"],
        rake_dev=res["rake_dev"], tensile=tensile,
        phi_mob=phi, i_mob=(phi - fp["phi_r"]) if np.isfinite(phi) else float("nan"),
        tan_phi=math.tan(phi * D2R) if np.isfinite(phi) else float("nan"),
        strength=strength, M=M,
        # NOT a factor of safety. 1/M is the ratio of available to
        # mobilised shear strength AT ONE POINT on one plane, under one
        # stress state. It carries no block geometry, no weight, no
        # tension crack and no water force, so it is not comparable with
        # a limit-equilibrium FoS and must not be quoted as one.
        sliding_ratio=(1.0 / M if M > 0 else float("inf")) if valid and np.isfinite(M) else float("nan"),
        FoS=float("nan"),   # deprecated; never a slope factor of safety
        phi_required=phi_req, valid=valid,
        signed_dip_traction=res["signed_dip_traction"], signed_strike_traction=res["signed_strike_traction"],
        applicability_margin=applicability_margin(sne / fp["JCS_n"]),
        stress_ratio=sne / fp["JCS_n"] if fp["JCS_n"] > 0 else float("nan"),
        K_planar=K_pl, K_topple=K_to, SKI=ski,
        # SKI_planar multiplies two things that describe the same mechanism:
        # can this plane slide, and is it close to sliding. SKI_topple does
        # not. Goodman & Bray toppling is a MOMENT problem set by column
        # slenderness, while M is a sliding ratio on the basal plane, so the
        # product is a screening score for ranking one cut against another,
        # not a derived toppling factor. It is reported as such and should
        # not be read as a toppling factor of safety.
        SKI_planar=ski, SKI_topple=float("nan"), quadrant=quad,
        SKI_topple_is_screening=True,
        terzaghi=W, terzaghi_alpha=W_alpha,
        M_conventional=M_conv, Ts_gravity=rg["Ts"],
        pythag_error=abs(float(t @ t) - (sn ** 2 + tau ** 2)),
        u_critical=critical_pressure(sn, tau, fp, p["phi_cap"]),
    )


def critical_pressure(sn, tau, fp, cap=70.0):
    """Pore pressure that brings the plane to M = 1, by bisection."""
    if sn <= 0 or tau <= 0:
        return float("nan")

    def M_of(u):
        s = sn - u
        if s <= 1e-9:
            return 1e9
        ph = min(fp["phi_r"] + fp["JRC_n"] * math.log10(fp["JCS_n"] / s), cap)
        tn = math.tan(ph * D2R)
        return 1e9 if tn <= 0 else tau / (s * tn)

    if M_of(0.0) >= 1.0:
        return 0.0
    lo, hi = 0.0, sn - 1e-6
    if M_of(hi) < 1.0:
        return float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if M_of(mid) < 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ------------------------------------------------------- orientation sweep
def orientation_sweep(p, sigma, fp):
    step = max(0.5, float(p["grid_step"]))
    sw = sk.sweep_orientations(sigma, fp["JRC_n"], fp["JCS_n"], fp["phi_r"],
                               u=p["u"], d_dip=step, d_dir=step,
                               cap=p["phi_cap"])
    DIP, DIR = sw["DIP"], sw["DIR"]
    K = sk.K_planar(DIP, DIR, p["psi_f"], p["alpha_f"], p["lateral"], p["soft"])
    M = np.asarray(sw["M"], float)
    Mc = np.where(np.isfinite(M), M, np.nan)
    SKI = 100.0 * K * np.clip(Mc, 0, SKI_M_CAP) / SKI_M_CAP
    sw["K"] = np.asarray(K, float)
    sw["SKI"] = SKI
    # Conventional flexural geometry over the grid; use basic friction.
    PHI = np.asarray(sw["PHI"], float)
    PHI_safe = p["phi_b"]
    K_to = sk.K_topple(DIP, DIR, p["psi_f"], p["alpha_f"], PHI_safe,
                       30.0, p["soft"])
    sw["K_topple"] = np.asarray(K_to, float)
    sw["SKI_topple"] = np.full_like(Mc, np.nan)
    sw["K_planar"] = sw["K"]
    sw["SKI_planar"] = SKI
    # equal-area pole coordinates of every grid node
    X, Y = sk.equal_area_pole(DIP, DIR)
    sw["X"], sw["Y"] = X, Y
    # summary statistics over the feasible region
    feas = sw["K"] >= 0.5
    finite = np.isfinite(Mc)
    W = sw["W"]
    sw["stats"] = {
        "M_max": float(np.nanmax(Mc)) if finite.any() else float("nan"),
        "M_max_dip": float(DIP[np.unravel_index(np.nanargmax(Mc), Mc.shape)])
        if finite.any() else float("nan"),
        "M_max_dir": float(DIR[np.unravel_index(np.nanargmax(Mc), Mc.shape)])
        if finite.any() else float("nan"),
        # Fractions are of hemisphere AREA, not of grid nodes. A uniform
        # (dip, dip_dir) grid piles nodes up at the pole -- every node in the
        # dip-0 row is the same horizontal plane -- and repeats the 0/360
        # meridian, so counting nodes overstated the shallow-dipping part of
        # the sphere. sk.area_fraction weights each node by sin(dip).
        "frac_M_gt1": sk.area_fraction(np.nan_to_num(Mc, nan=0.0) > 1.0, W)
        if finite.any() else 0.0,
        "frac_feasible": sk.area_fraction(feas, W),
        "frac_critical": sk.area_fraction(
            feas & (np.nan_to_num(Mc, nan=0.0) > 1.0), W),
        "frac_tensile": sk.area_fraction(sw["TENSILE"], W),
        "frac_valid": sk.area_fraction(sw["VALID"], W),
        "frac_valid_M_ge1": sk.area_fraction(sw["VALID"] & (M >= 1.0), W),
    }
    return sw


# ----------------------------------------- Monte Carlo input spec
MC_SPEC = [
    ("gamma",   "normal",    0.5),
    ("GSI",     "normal",    5.0),
    ("R",       "uniform",   None),
    ("alpha_H", "normal",   15.0),
    ("phi_b",   "normal",    1.5),
    ("r_wet",   "normal",    2.0),
    ("R_dry",   "normal",    2.5),
    ("JRC0",    "normal",    1.5),
    ("L_n",     "lognormal", 0.35),
]


def monte_carlo(p, which_set=0, n=None, seed=None, progress=None):
    """Propagate input uncertainty to the mobilisation ratio of one set."""
    p = resolve_anchor(p)
    n = int(n or p["mc_samples"])
    rng = np.random.default_rng(int(seed if seed is not None else p["mc_seed"]))
    js = p["sets"][which_set]

    p = dict(p, JRC0=js.get("JRC", js.get("JRC0", p["JRC0"])))
    spread = float(p.get("mc_spread", 1.0))
    S = {}
    for key, kind, sd in MC_SPEC:
        base = p[key]
        if kind == "normal":
            S[key] = rng.normal(base, sd*spread, n)
        elif kind == "uniform":
            S[key] = rng.uniform(max(0,base-.3*spread), min(1,base+.3*spread), n)
        else:
            S[key] = rng.lognormal(np.log(max(base, 1e-6)), sd*spread, n)
    S["dip"] = rng.normal(js["dip"], 4.0*spread, n)
    S["dip_dir"] = rng.normal(js["dip_dir"], 8.0*spread, n)

    for key, lo, hi in [("GSI",1,100),("gamma",1,50),("JRC0",0,20),("phi_b",.1,89),("r_wet",.1,100),("R_dry",.1,100),("dip",0,90),("L_n",p["L_0"],np.inf)]:
        S[key] = np.clip(S[key],lo,hi)
    if progress:
        progress(f"Monte Carlo, {n} samples ...")
    M, sne, tau, phi = _mc_eval(p, S)

    ok = np.isfinite(M) & (M >= 0)
    n_bad = int((~ok).sum())
    n_neg = int((np.asarray(sne) <= 0).sum())
    if not ok.any():
        raise ValueError(f"{js['name']}: no finite compressive samples; {n_neg}/{n} nonpositive effective normal stress")
    res = {
        "n": n, "set": js["name"], "M": M[ok],
        # A sample is discarded when the chain cannot return a finite
        # ratio: a non-positive effective normal stress, or a state the
        # declared regime cannot hold.  The count is reported rather than
        # absorbed, because a large discard rate means the distribution
        # being summarised is not the distribution that was sampled.
        "n_used": int(ok.sum()), "n_discarded": n_bad,
        "frac_discarded": float(n_bad) / max(n, 1),
        "n_nonpositive_sigma_n": n_neg,
        "mean": float(np.mean(M[ok])), "sd": float(np.std(M[ok])),
        "p5": float(np.percentile(M[ok], 5)),
        "p50": float(np.percentile(M[ok], 50)),
        "p95": float(np.percentile(M[ok], 95)),
        "p_gt1": float(np.mean(M[ok] > 1.0)),
        "p_gt08": float(np.mean(M[ok] > 0.8)),
        "sigma_n_mean": float(np.mean(sne[ok])), "sigma_n_sd": float(np.std(sne[ok])),
        "tau_mean": float(np.mean(tau[ok])), "tau_sd": float(np.std(tau[ok])),
        "phi_mean": float(np.mean(phi[ok])), "phi_sd": float(np.std(phi[ok])),
    }
    # Report both all finite and strictly applicable distributions, without
    # changing the native all-finite keys used by the interface.
    JCS = 10**(0.00088*S["gamma"]*S["R_dry"]+1.01)*(S["L_n"]/p["L_0"])**(-0.03*S["JRC0"])
    ratio = sne/JCS
    retained = ok & (ratio > 0.01) & (ratio < 0.30)
    v = M[retained]
    R=S["R"]; D=p.get("D_regional",0); E=100*(1-D/2)/(1+np.exp((75+25*D-S["GSI"])/11))
    if p["E_override"]>0: E=p["E_override"]
    raw=np.full(n,p["k_override"]) if p["k_override"]>0 else .25+7*E*(.001+1/p["z_ref"])
    kk=clamp_k(raw,R,p["regime"],p["mu"],p["k_cap"])[0]
    res.update(n_isotropic=int(np.sum(kk==1)),n_retained=int(retained.sum()), frac_retained=float(retained.mean()),
               p_gt1_retained=float(np.mean(v>1)) if len(v) else float("nan"),
               retained_percentiles=np.percentile(v,[5,50,95]) if len(v) else np.full(3,np.nan),
               n_marginal=int((ok & (ratio>=.008) & (ratio<=.012)).sum()))
    # One-at-a-time variance diagnostic.  Each input in turn is frozen at
    # its mean and the run repeated; the drop in the variance of M is
    # attributed to that input.  This is NOT a Sobol decomposition: the
    # shares do not account for interactions, are not guaranteed to sum
    # to a hundred, and can mislead where two inputs act together.  It is
    # reported as a diagnostic for ranking inputs, not as a variance
    # decomposition.
    tot = float(np.var(M[ok]))
    shares = []
    if tot > 1e-24:
        for key in list(S.keys()):
            S2 = dict(S)
            S2[key] = np.full(n, float(np.mean(S[key])))
            M2 = _mc_eval(p, S2)[0]
            ok2 = np.isfinite(M2)
            if not ok2.any():
                continue
            shares.append((key, 100.0 * (1 - float(np.var(M2[ok2])) / tot)))
        shares.sort(key=lambda t: -t[1])
    res["shares"] = shares
    return res


def _mc_eval(p, S):
    """Vectorised forward chain. Mirrors stress_chain + analyse_set."""
    z = p["z_ref"]
    gamma = S["gamma"]
    Sv = gamma * z / 1000.0
    D = float(p.get("D_regional", 0.0))      # regional, not near-face
    E_h = (100000.0 * (1 - D / 2.0) /
           (1.0 + np.exp((75 + 25 * D - S["GSI"]) / 11.0)) / 1000.0)
    if p["E_override"] > 0:
        E_h = p["E_override"]
    k_ov = float(p.get("k_override", 0.0) or 0.0)
    R = np.asarray(S["R"], float)
    reg = p["regime"]
    k_raw = (np.full(np.shape(R), k_ov) if k_ov > 0
             else 0.25 + 7 * E_h * (0.001 + 1.0 / z))
    # Same bound as stress_chain. Clipping at the
    # constant cap alone -- what this routine used to do -- left 23.6% of
    # samples outside the band the declared regime permits at the stock
    # inputs: 21.5% above Sibson's ceiling and 2.1% below the Andersonian
    # floor. Those are not improbable states, they are impossible ones, and
    # they were being counted into the mean and the exceedance probability.
    k, _, _ = clamp_k(k_raw, R, reg, p["mu"], p["k_cap"])
    SH, Sh = sk.split_horizontal_array(Sv, k, R, reg)
    aH = S["alpha_H"] * D2R
    sA, cA = np.sin(aH), np.cos(aH)
    sxx = SH * sA ** 2 + Sh * cA ** 2
    syy = SH * cA ** 2 + Sh * sA ** 2
    sxy = (SH - Sh) * sA * cA
    ps, ad = S["dip"] * D2R, S["dip_dir"] * D2R
    nx = np.sin(ps) * np.sin(ad)
    ny = np.sin(ps) * np.cos(ad)
    nz = np.cos(ps)
    tx = sxx * nx + sxy * ny
    ty = sxy * nx + syy * ny
    tz = Sv * nz
    sn = nx * tx + ny * ty + nz * tz
    sne = sn - p["u"]
    # Direct residual vector avoids catastrophic cancellation at low shear.
    tau = np.sqrt((tx-sn*nx)**2 + (ty-sn*ny)**2 + (tz-sn*nz)**2)
    iso = (SH == Sv) & (Sh == Sv)
    sne = np.where(iso, Sv-p["u"], sne)
    tau = np.where(iso, 0.0, tau)
    phi_r = (S["phi_b"] - 20) + 20 * (S["r_wet"] / S["R_dry"])
    JCS0 = 10.0 ** (0.00088 * gamma * S["R_dry"] + 1.01)
    rr = S["L_n"] / p["L_0"]
    JRCn = S["JRC0"] * rr ** (-0.02 * S["JRC0"])
    JCSn = JCS0 * rr ** (-0.03 * S["JRC0"])
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = np.minimum(phi_r + JRCn * np.log10(JCSn / np.where(sne > 0, sne, np.nan)),
                         p["phi_cap"])
        M = tau / (sne * np.tan(phi * D2R))
    M = np.where((sne > 0) & (phi > 0) & (phi < 90) & (phi_r > 0), M, np.nan)
    return M, sne, tau, phi


# ------------------------------------------------ one-at-a-time sensitivity
def local_sensitivity_spec(p):
    """Illustrative local ranges, not measured confidence intervals."""
    specs = [("GSI", "GSI", 10, 1, 100), ("R", "Stress ratio R", .2, 0, 1),
             ("alpha_H", "SHmax azimuth (deg)", 20, -360, 720),
             ("phi_b", "Basic friction (deg)", 3, .1, 89),
             ("u", "Pore pressure (MPa)", .3, 0, np.inf),
             ("JRC0", "JRC", 2, 0, 20), ("r_wet", "Wet rebound", 5, .1, 100),
             ("R_dry", "Dry rebound", 5, .1, 100), ("gamma", "Unit weight", 1, .1, 50),
             ("L_n", "Joint length (m)", .5*p["L_n"], p["L_0"], np.inf),
             ("H_cut", "Cut height (m), depth=2H", .25*p["H_cut"], .1, np.inf)]
    return [(k,l,max(a,p[k]-d),min(b,p[k]+d)) for k,l,d,a,b in specs]


def sensitivity(p, which_set=0, spec=None):
    """Move one input across its range with everything else held fixed."""
    depth_is_rule = p.get("z_ref_from_rule", float(p.get("z_ref",0))<=0)
    p = resolve_anchor(p)
    p["z_ref_from_rule"] = depth_is_rule
    p = dict(p, JRC0=p["sets"][which_set].get("JRC", p["sets"][which_set].get("JRC0",p["JRC0"])))
    base = _M_only(p, which_set)
    rows = []
    for key, label, lo, hi in (spec if spec is not None else local_sensitivity_spec(p)):
        a = dict(p)
        a[key] = lo
        if key == "H_cut" and p.get("z_ref_from_rule"): a["z_ref"] = p["depth_multiple"]*lo
        if key == "JRC0": a["sets"] = [dict(j, JRC=lo) if i==which_set else dict(j) for i,j in enumerate(p["sets"])]
        M_lo = _M_only(a, which_set)
        a = dict(p)
        a[key] = hi
        if key == "H_cut" and p.get("z_ref_from_rule"): a["z_ref"] = p["depth_multiple"]*hi
        if key == "JRC0": a["sets"] = [dict(j, JRC=hi) if i==which_set else dict(j) for i,j in enumerate(p["sets"])]
        M_hi = _M_only(a, which_set)
        if not (np.isfinite(M_lo) and np.isfinite(M_hi)):
            continue
        rows.append({"key": key, "label": label, "lo": lo, "hi": hi,
                     "M_lo": M_lo, "M_hi": M_hi,
                     "span": abs(M_hi - M_lo),
                     "direction": "rises" if M_hi > M_lo else "falls"})
    rows.sort(key=lambda r: -r["span"])
    # the joint's own orientation, varied about its mean
    return {"base": base, "rows": rows}


def _M_only(p, which_set=0):
    # DO NOT hoist friction_params() out of this function or cache it.
    # It is called here with a PERTURBED p by both monte_carlo() and
    # sensitivity(), and six of its eight inputs (gamma, phi_b, r_wet,
    # R_dry, JRC0, L_n) are among the perturbed variables.  Caching it
    # silently zeroes the influence of JRC0, r_wet, L_n, R_dry and gamma
    # and corrupts u and phi_b -- the whole uncertainty analysis dies
    # quietly, with no error.  It costs about ten arithmetic operations.
    try:
        st = stress_chain(p)
        j = p["sets"][which_set]
        q = dict(p, JRC0=j.get("JRC", j.get("JRC0",p["JRC0"])))
        fp = friction_params(q)
        r = analyse_set(q, j, st["sigma"], fp)
        return r["M"]
    except Exception:
        return float("nan")


# --------------------------------------------------------- the full run
# Optional mechanism-specific toppling (SIKA 5.2).
# All mechanical quantities use kN, m, kPa internally; tensile strength MPa.
def _positive(**values):
    for name, value in values.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be finite and positive')


def _angle(name, x, maximum=90):
    if not math.isfinite(x) or not 0 <= x < maximum:
        raise ValueError(f'{name} must be in [0, {maximum}) degrees')
    return math.radians(x)


def _ratio(demand, capacity):
    return demand / capacity if capacity > 0 else (math.inf if demand > 0 else None)


def block_toppling(b, h, base_dip, gamma, phi_base, width=1.0):
    """b along basal plane; h perpendicular to base; width out of section.
    Base dips out of slope; detached block. Ratios are isolated-block tests.
    """
    _positive(b=b, h=h, gamma=gamma, width=width, phi_base=phi_base)
    a = _angle('base_dip', base_dip)
    ph = _angle('phi_base', phi_base)
    W = gamma*b*h*width
    N, T = W*math.cos(a), W*math.sin(a)
    drive, resist = T*h/2, N*b/2
    mt, ms = _ratio(drive, resist), _ratio(T, N*math.tan(ph))
    return dict(weight_kN=W, normal_kN=N, downslope_kN=T,
                driving_moment_kNm=drive, resisting_moment_kNm=resist,
                M_rotation=mt, M_base_sliding=ms,
                rotation_threshold=mt >= 1, sliding_threshold=ms >= 1)


def flexural_column(t, L, lean_out, gamma, tensile_strength_MPa,
                    width=1.0, q_external=0.0):
    """Fixed-base rectangular column, t perpendicular to column axis in
    bending plane, L unsupported axial length, lean_out from vertical.
    q_external: signed uniform transverse line load (kN/m), independent
    of self weight. No additional axial load. Linear first-order bending.
    """
    _positive(t=t, L=L, gamma=gamma, tensile_strength_MPa=tensile_strength_MPa, width=width)
    if not math.isfinite(q_external):
        raise ValueError('q_external must be finite')
    a = _angle('lean_out', lean_out)
    A, Z = width*t, width*t*t/6
    qg = gamma*A*math.sin(a)
    N = gamma*A*L*math.cos(a)
    moment = (qg+q_external)*L**2/2
    tensile = max(0.0, abs(moment)/Z - N/A)
    return dict(weight_kN=gamma*A*L, axial_compression_kN=N,
                q_gravity_kN_per_m=qg, root_moment_kNm=moment,
                bending_direction='outward' if moment > 0 else ('inward' if moment < 0 else 'none'),
                tensile_stress_MPa=tensile/1000,
                M_flexural=tensile/(1000*tensile_strength_MPa),
                tensile_threshold=tensile >= 1000*tensile_strength_MPa)



def toppling_results(p, sets):
    """Optional 2-D isolated-element models, NOT regional-stress toppling.

    p['toppling_geometry'] maps exact set names to optional 'block' and
    'flexural' dictionaries. Each model requires confirmed=True, affirming
    the geometry/support assumptions below. Example:
      {'J1': {'block': {'confirmed': True, 'b': .5, 'h': 2.,
                         'base_dip': 25., 'phi_base': 35.},
              'flexural': {'confirmed': True, 't': .2, 'L': 4.,
                            'lean_out': 25., 'tensile_strength_MPa': 2.}}}
    Block: detached rectangular element, axis normal to outward-dipping
    base, 2-D section in actual movement direction, no side forces/water.
    Flexural: isolated fixed-base prismatic column, outward lean measured
    in bending plane; optional signed independent local line load q_external
    (kN/m). No axial external force or buckling. Width defaults to 1 m.
    Site gamma is used. No regional traction is applied to a free face.
    Mechanical models are evaluated only for explicitly confirmed geometry.
    """
    geometry = p.get('toppling_geometry', {})
    if not isinstance(geometry, dict):
        raise InputError('toppling_geometry must be a mapping keyed by set name')
    unknown = set(geometry) - {s['name'] for s in sets}
    if unknown:
        raise InputError(f'Unknown toppling set name(s): {sorted(unknown)}')
    out = []
    for s in sets:
        delta = abs((s['dip_dir'] - p['alpha_f']) % 360 - 180)
        margin = p['psi_f'] + s['dip'] - 90 - p['phi_b']
        eligible = bool(margin > 0 and delta < 30)
        row = dict(set=s['name'], K_topple=s['K_topple'],
                   angular_margin_deg=margin, antidip_misalignment_deg=delta,
                   flexural_screen=eligible, ambient_M=s['M'])
        g = geometry.get(s['name'], {})
        if not isinstance(g, dict) or set(g) - {'block', 'flexural'}:
            raise InputError(f"{s['name']}: toppling geometry must contain block and/or flexural mappings")
        for name, fn in [('block', block_toppling), ('flexural', flexural_column)]:
            row[name] = None
            row[name+'_status'] = 'not evaluated: geometry not supplied'
            if name not in g:
                continue
            if not isinstance(g[name], dict):
                raise InputError(f"{s['name']}: {name} geometry must be a mapping")
            kw = dict(g[name])
            if kw.pop('confirmed', False) is not True:
                row[name+'_status'] = 'not evaluated: geometry/support not confirmed'
                continue
            try:
                row[name] = fn(gamma=p['gamma'], **kw)
            except (TypeError, ValueError, OverflowError) as exc:
                raise InputError(f"{s['name']}: invalid {name} geometry: {exc}") from exc
            row[name+'_status'] = 'isolated-element threshold assessment'
            if name == 'flexural' and not eligible:
                row[name+'_status'] += '; outside conventional flexural screen'
        out.append(row)
    return out


def toppling_self_test():
    """Analytical checks, not physical validation."""
    a = math.degrees(math.atan(.25))
    r = block_toppling(.5, 2, a, 26, 35)
    assert math.isclose(r['M_rotation'], 1, rel_tol=1e-12)
    assert math.isclose(r['M_base_sliding'], .25/math.tan(math.radians(35)))
    assert block_toppling(1,2,0,26,35)['M_rotation'] == 0
    assert flexural_column(.2,4,0,26,2)['M_flexural'] == 0
    a = math.radians(25)
    expected = max(0,3*26*4**2*math.sin(a)/.2-26*4*math.cos(a))/1000
    r = flexural_column(.2,4,25,26,2)
    assert math.isclose(r['tensile_stress_MPa'], expected, rel_tol=1e-12)
    assert math.isclose(r['M_flexural'], expected/2, rel_tol=1e-12)
    assert flexural_column(.2,4,25,26,2,q_external=1)['M_flexural'] > r['M_flexural']
    assert math.isclose(block_toppling(.5,2,25,26,35,width=3)['M_rotation'],block_toppling(.5,2,25,26,35)['M_rotation'])
    try:
        block_toppling(0,2,25,26,35)
    except ValueError:
        pass
    else:
        raise AssertionError('invalid block width accepted')
    return True


def analyse(p, progress=None):
    """Run everything the options ask for and return one results dictionary."""
    def say(m):
        if progress:
            progress(m)

    # The depth comes from the rule of Section 2.4 unless the caller gave
    # one.  Doing it first means every later stage, the warnings included,
    # sees the depth actually used rather than a placeholder.
    p = resolve_anchor(p)

    # A hillside steeper than the cut it contains is not a geometry this
    # formulation can represent: the removed-overburden depth of Equation
    # (zv) goes negative and used to be clamped to zero in silence.  It is
    # a data problem, usually a benched or compound profile recorded as a
    # single angle, and it is reported rather than absorbed.
    # validate() already reports beta >= psi_f, so it is not repeated here.
    warnings = validate(p)
    if p.get("z_ref_from_rule"):
        z_1, mult = hydrostatic_limit(p)
        warnings.append(
            f"Reference depth set from the cut height: "
            f"{p.get('depth_multiple', DEPTH_MULTIPLE):g} x H = "
            f"{p['z_ref']:.1f} m. The ambient field is Sheorey's at that "
            f"depth, with no topographic correction and no removed-"
            f"overburden correction. The raw Sheorey ratio crosses unity at "
            f"{z_1:.1f} m ({mult:.2f} cut heights), where such a crossing exists.")
    say("Stress chain ...")
    st = stress_chain(p)
    fp = friction_params(p)
    if not st["split_ok"]:
        raise InputError(st["split_msg"])
    if not st["admissible"]:
        warnings.append(
            f"The stress state is not frictionally admissible: the ratio "
            f"{st['adm_ratio']:.3f} exceeds the Sibson limit "
            f"{st['q_limit']:.3f} for mu = {p['mu']:g}. It would need "
            f"mu = {st['mu_needed']:.3f}. This state cannot exist in the "
            "crust; revise the inputs rather than reporting the result.")

    say("Resolving onto the discontinuity sets ...")
    sets = [analyse_set(p, s, st["sigma"], friction_params(dict(p, JRC0=s.get("JRC", s.get("JRC0",p["JRC0"]))))) for s in p["sets"]]

    toppling = toppling_results(p, sets)

    say("Sweeping all orientations ...")
    sweep = orientation_sweep(p, st["sigma"], fp)

    say("Sweeping candidate face angles ...")
    try:
        angle_sweep = kinematic_angle_screen(p)
    except Exception as exc:
        angle_sweep = None
        warnings.append(f"The face-angle sweep did not complete: {exc}")

    n_out = sum(1 for s in sets if not s.get("valid", True))
    if n_out:
        warnings.append(
            f"{n_out} of {len(sets)} sets resolve a normal stress outside "
            f"the interval over which Barton and Bandis calibrated the "
            f"strength relation. The mobilised angle there is an "
            f"extrapolation of unknown error; the deterministic K–M field is indeterminate.")

    by_name = {s["name"]: s for s in sets}
    if len(by_name) != len(sets):
        raise InputError("Each joint set needs a unique name for wedge pairing.")
    wedges = sk.wedge_screen(p["sets"], p["psi_f"], p["alpha_f"], p["phi_b"], by_name)
    candidates = [w["pair"] for w in wedges if w["slides"]]
    if wedges:
        names = " (" + ", ".join(candidates) + ")" if candidates else ""
        warnings.append(
            f"{len(candidates)} wedge candidate(s) meet the daylight and basic friction "
            f"criteria{names}. Ambient mobilisation is reported separately on each "
            "bounding plane. Wedge equilibrium is not established.")

    tens = [s["name"] for s in sets if s["tensile"]]
    if tens:
        warnings.append(
            "These sets are in tension, so the frictional model does not "
            "apply to them and M is reported as undefined: "
            + ", ".join(tens) + ".")

    mc_all, sens_all = [], []
    for i, js in enumerate(p["sets"]):
        for enabled, fn, dest in [(p["do_mc"], monte_carlo, mc_all), (p["do_sens"], sensitivity, sens_all)]:
            if enabled:
                try:
                    result = fn(p, i)
                    result["set"] = js["name"]
                    dest.append(result)
                except Exception as exc:
                    warnings.append(f"{js['name']}: {fn.__name__} failed: {exc}")
    mc = mc_all[0] if mc_all else None
    sens = sens_all[0] if sens_all else None

    say("Done.")
    return {"params": dict(p), "stress": st, "friction": fp, "sets": sets,
            "sweep": sweep, "angle_sweep": angle_sweep,
            "mc": mc, "sens": sens, "mc_all": mc_all, "sens_all": sens_all, "wedges": wedges,
            "toppling": toppling,
            "warnings": warnings, "version": VERSION,
            "timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S")}


# ------------------------------------------------------------- persistence
def save_project(p, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"sika_version": VERSION, "params": p}, f, indent=2)


def load_project(path):
    with open(path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    p = dict(DEFAULTS)
    p.update(raw.get("params", raw))
    # keep unknown keys out, and fill in anything a newer default added
    for k, v in DEFAULTS.items():
        p.setdefault(k, v)
    return p


# =====================================================================
#  sika_analytic.py
# =====================================================================

D2R = math.pi / 180.0


# ----------------------------------------------------------------- geometry
def geometry_admissible(psi_f, beta):
    """Is the cut steeper than the hillside it replaces?  (beta < psi_f)"""
    return float(beta) < float(psi_f) - 1e-9


def admissible_k(R, regime, mu):
    """The ceiling (or floor) on k that the Sibson limit actually permits.

    k = (S_Hmax + S_hmin) / 2 sigma_v, so the Andersonian ordering fixes which
    side of unity k falls on, and the frictional limit fixes how far it can go.
    Returns (k_lo, k_hi).  The constant cap of 2.8 used elsewhere is NOT this
    number: for reverse faulting at R = 0.5 and mu = 0.6 the true ceiling is
    2.590, so a state can pass the constant cap and still be impossible.
    """
    q = sk.frictional_limit(mu)
    R = np.asarray(R, dtype=float) if np.ndim(R) else float(R)
    one = np.ones_like(R) if np.ndim(R) else 1.0
    if regime == "RF":
        return one, (q * (1.0 + R) + 1.0 - R) / 2.0
    if regime == "NF":
        return (R + (2.0 - R) / q) / 2.0, one
    # strike-slip: k = (1+x)/(2(R + x(1-R))) with x = S_hmin/S_Hmax in [1/q, 1]
    xk = lambda x: (1.0 + x) / (2.0 * (R + x * (1.0 - R)))
    a, b = xk(1.0 / q), xk(1.0)
    return np.minimum(a, b), np.maximum(a, b)


def clamp_k(k_raw, R, regime, mu, k_cap, respect_admissibility=True):
    """The single place where k is bounded.  Returns (k, capped, floored).

    Three separate rules used to live in three separate code paths, and they
    disagreed.  stress_chain clipped at the constant k_cap alone, so a state
    could pass it and still exceed the Sibson ceiling, and an RF site whose
    Sheorey k fell below unity kept that value and then failed the
    horizontal split.  Earlier drafts applied the ceiling AND the regime
    floor.  make_ambient_model applied the constant alone.  The same site
    could therefore come out RF-consistent on one path and not on the other.

    Both bounds are physics, not numerics.  The ceiling is Sibson's: a crust
    holding more differential stress than optimally oriented faults can carry
    would already have slipped.  The floor is Andersonian: reverse faulting
    means the vertical stress is the least principal stress, so k >= 1, and
    normal faulting means k <= 1.  k_cap is a user guard that sits on top of
    the ceiling, never underneath it.
    """
    k_lo, k_hi = admissible_k(R, regime, mu)
    hi = np.minimum(float(k_cap), k_hi) if respect_admissibility else float(k_cap)
    lo = k_lo if respect_admissibility else 0.0
    k = np.asarray(k_raw, dtype=float) if np.ndim(k_raw) else float(k_raw)
    if np.any(hi < lo):
        raise ValueError("Numerical cap incompatible with regime bounds")
    capped, floored = k > hi, k < lo
    out = np.minimum(np.maximum(k, lo), hi)
    if not np.ndim(k_raw) and not np.ndim(R):
        return float(out), bool(capped), bool(floored)
    return out, capped, floored


# =====================================================================
#  sika_plots.py
# =====================================================================

D2R = np.pi / 180.0

MODE = "journal"         # "journal" | "grey" | "legacy"

# --------------------------------------------------------------- colour
# Three rules decided this palette, and none of them is taste.
#
# 1. CATEGORICAL hues identify discontinuity sets, so they must stay apart
#    under colour-vision deficiency.  The old set paired #c0392b with
#    #2e7d32 -- red against green -- which is the textbook deuteranopia
#    failure.  These are the Okabe-Ito hues, ordered so the first four are
#    the best separated: worst all-pairs separation is dE 11.0 deuteranopic,
#    15.6 normal.  Slots five and six fall to dE 7.6 deuteranopic, which is
#    acceptable only because every set also carries a printed number.
#
# 2. SEQUENTIAL data (K, SKI) is magnitude with no threshold, so it gets one
#    hue running light to dark.  A single hue survives greyscale printing;
#    a rainbow does not.
#
# 3. M IS NOT SEQUENTIAL.  It has a real threshold at 1, which makes it
#    polarity data, and polarity takes a diverging map: cool below 1, a
#    neutral grey at 1, warm above.  Mapping it 0-2 on a single ramp was
#    what made a safe slope render as a uniform dark blob -- all the
#    structure was squeezed into the bottom third of the scale.  Centring
#    the map on 1 gives the whole cool half to the range that actually
#    occurs, and anything above 1 leaves the cool half entirely.

# Not a textbook diverging map.  A diverging map puts a neutral grey at the
# midpoint, which is right when the midpoint is a neutral reference such as
# zero change.  M = 1 is not neutral -- it is the value at which the joint
# slips -- so it gets the most visible event in the whole ramp instead: a
# hue flip.  Below 1 the scale runs pale to deep blue, so the range that
# actually occurs on a stable slope uses the full ramp; at 1 it jumps to
# orange and darkens to near-black red.  Nothing above 1 can be mistaken for
# anything below it, in colour or in greyscale.
# The stops are positioned, not evenly spaced: with TwoSlopeNorm(0, 1, 2)
# the value M = 1 sits at 0.5 of the ramp, so the flip is pinned there.
_CM_DIV = LinearSegmentedColormap.from_list(
    "sika_thresh", [(0.000, "#F7FBFF"), (0.140, "#C6DBEF"),
                    (0.300, "#6BAED6"), (0.410, "#2171B5"),
                    (0.4995, "#08306B"),
                    (0.5005, "#D55E00"), (0.720, "#A23A00"),
                    (1.000, "#7F2704")], N=512)
_CM_DIV_G = LinearSegmentedColormap.from_list(
    "sika_thresh_g", [(0.000, "#FFFFFF"), (0.140, "#D9D9D9"),
                      (0.300, "#A8A8A8"), (0.410, "#6E6E6E"),
                      (0.4995, "#2B2B2B"),
                      (0.5005, "#9A9A9A"), (0.720, "#5A5A5A"),
                      (1.000, "#111111")], N=512)

_PAL = {
    # "face" fills a region that means solid material: the rock below the
    # topography, and the body of a tornado bar.  The panel is white, so it
    # is a light grey that still reads as a fill against both the page and
    # the #D0D0D0 grid.
    "journal": {"cmap": "Blues", "cmap_r": "Blues_r", "cmap_div": _CM_DIV,
                "accent": "#B3300A", "accent2": "#0072B2",
                "accent3": "#009E73", "face": "#E4E4E4",
                "series": ["#0072B2", "#D55E00", "#009E73",
                           "#E69F00", "#CC79A7", "#56B4E9"]},
    "grey":    {"cmap": "Greys", "cmap_r": "Greys_r", "cmap_div": _CM_DIV_G,
                "accent": "black", "accent2": "0.25",
                "accent3": "0.45", "face": "0.90",
                "series": ["black", "0.35", "0.55", "0.70", "0.20", "0.45"]},
    "legacy":  {"cmap": "viridis", "cmap_r": "viridis_r",
                "cmap_div": "viridis",
                "accent": "#c0392b", "accent2": "#1f6fb4",
                "accent3": "#2e7d32", "face": "#f2f2f2",
                "series": ["#1f6fb4", "#c0392b", "#2e7d32",
                           "#8e44ad", "#d68910", "#17a2b8"]},
}
_PAL["colour"] = _PAL["journal"]      # old name, so saved projects still load


def pal():
    return _PAL.get(MODE, _PAL["journal"])


# ----------------------------------------------------------- style sheet
# Every figure is drawn through style(), which is the single place the
# style sheet and the font are applied.  Nothing here imports pyplot: the
# library stays usable headless, so matplotlib.style and matplotlib.rcParams
# are used directly instead.
#
# Font resolution is a stack, not a single name.  matplotlib walks
# rcParams["font.sans-serif"] and takes the first face it can find, so a
# machine without Noto Sans degrades to the next entry rather than failing.
# The preferred name is reported once if it is missing, because a figure
# that silently comes out in DejaVu Sans looks like a bug.
_FONT_FALLBACK = ["Noto Sans", "Noto Sans Display", "Open Sans",
                  "Source Sans Pro", "Liberation Sans", "Arial",
                  "Helvetica", "DejaVu Sans", "sans-serif"]
_STYLE_KEY = [None]
_FONT_NOTE = [False]


def installed_fonts():
    """Family names matplotlib can actually resolve on this machine."""
    from matplotlib import font_manager
    return {f.name for f in font_manager.fontManager.ttflist}


def font_stack(preferred=None):
    """The preferred family first, then the fallbacks, with no repeats."""
    want = preferred or FONT_FAMILY
    return [want] + [f for f in _FONT_FALLBACK if f != want]


def _has_glyph(codepoint):
    """Does the font that will actually be used carry this character?

    Returns True when it cannot be determined, so an unreadable font file or
    a missing fontTools never turns into a crash in the middle of plotting.
    """
    try:
        from matplotlib import font_manager
        from fontTools.ttLib import TTFont
        path = font_manager.findfont(
            font_manager.FontProperties(family=font_stack()))
        with TTFont(path, fontNumber=0, lazy=True) as f:
            return any(codepoint in t.cmap for t in f["cmap"].tables)
    except Exception:
        return True


def setup_style(force=False):
    """Apply PLOT_STYLE and FONT_FAMILY to every figure drawn afterwards.

    Idempotent: the work is skipped unless the style, font or colour mode
    has changed since the last call, so style() can call it per figure.
    """
    key = (PLOT_STYLE, FONT_FAMILY, MODE)
    if not force and _STYLE_KEY[0] == key:
        return
    _STYLE_KEY[0] = key

    # Submodules of matplotlib are not attributes of the package until they
    # are imported, so these two cannot be hoisted to the top of the file
    # without pulling the whole style machinery in at import time.
    from matplotlib import style as _mstyle
    from cycler import cycler as _cycler

    if PLOT_STYLE:
        try:
            _mstyle.use(PLOT_STYLE)
        except (OSError, ValueError) as exc:
            print(f"  note: style {PLOT_STYLE!r} is not available ({exc}); "
                  f"keeping the current one")

    stack = font_stack()
    have = installed_fonts()
    if FONT_FAMILY not in have and not _FONT_NOTE[0]:
        _FONT_NOTE[0] = True
        got = next((f for f in stack if f in have), "the matplotlib default")
        print(f"  note: {FONT_FAMILY!r} is not installed; figures use {got!r}. "
              f"On Debian or Ubuntu: apt install fonts-noto-core")

    rc = matplotlib.rcParams
    rc["font.family"] = "sans-serif"
    rc["font.sans-serif"] = stack
    # Mathtext has its own font set.  Left alone it stays DejaVu, so a
    # label reading "sigma_n' (MPa)" would mix two faces in one line.
    rc["mathtext.fontset"] = "custom"
    for slot in ("rm", "it", "bf", "sf", "tt", "cal"):
        rc[f"mathtext.{slot}"] = stack[0] if stack[0] in have else "DejaVu Sans"
    rc["mathtext.it"] = f"{rc['mathtext.rm']}:italic"
    rc["mathtext.bf"] = f"{rc['mathtext.rm']}:bold"

    # Matplotlib writes negative tick labels with U+2212 MINUS SIGN, not the
    # ASCII hyphen.  Noto Sans has no glyph for it, so every negative tick
    # came out as a tofu box the moment the font was switched.  Rather than
    # disable the typographic minus unconditionally, the resolved face is
    # asked whether it carries the glyph, so a font that does keeps it.
    rc["axes.unicode_minus"] = _has_glyph(0x2212)

    # ggplot paints the figure as well as the axes.  A report figure is
    # pasted onto a white page, so the canvas stays white and only the axes
    # keep the style's panel colour.
    # ggplot paints the panel #E5E5E5 and draws the grid on it in white.
    # The layout is what was wanted, the grey panel is not: these figures go
    # onto a white page, and a grey rectangle behind every plot both eats
    # ink and lowers the contrast of the data drawn on it.  So the panel is
    # white and the grid inverts to light grey -- the same geometry, the
    # same weights, read the other way round.
    rc["figure.facecolor"] = "white"
    rc["savefig.facecolor"] = "white"
    rc["axes.facecolor"] = "white"
    rc["axes.edgecolor"] = "#B0B0B0"
    rc["axes.linewidth"] = 0.8
    rc["grid.color"] = "#D0D0D0"
    rc["axes.axisbelow"] = True
    rc["legend.facecolor"] = "white"
    rc["legend.edgecolor"] = "#CCCCCC"
    if MODE == "grey":
        rc["axes.labelcolor"] = "black"
        rc["text.color"] = "black"
        rc["xtick.color"] = rc["ytick.color"] = "#333333"
    # The categorical cycle stays Okabe-Ito. ggplot's own cycle pairs
    # #E24A33 with #8EBA42, which is the red-green failure the palette
    # above was chosen to avoid.
    rc["axes.prop_cycle"] = _cycler(color=pal()["series"])


def _grid(ax, axis="both", which="major"):
    """Grid drawn in the active style.

    The call sites used to pass alpha=0.25, lw=0.5, which suited a dark grid
    on a white axes.  ggplot draws a WHITE grid on a grey panel, and a white
    line at quarter alpha over that is invisible, so every parameter comes
    from the style sheet rather than being fixed here.
    """
    rc = matplotlib.rcParams
    ax.set_axisbelow(True)
    common = dict(axis=axis, color=rc["grid.color"],
                  linestyle=rc["grid.linestyle"], alpha=rc["grid.alpha"])
    if which in ("major", "both"):
        ax.grid(True, which="major", linewidth=rc["grid.linewidth"], **common)
    if which in ("minor", "both"):
        # A log axis has nine minor lines per decade. At full weight they
        # read as a stripe pattern rather than a grid, so they are halved.
        ax.grid(True, which="minor",
                linewidth=0.5 * rc["grid.linewidth"], **common)


def _log_ticks(ax, which="x"):
    """Plain-text decade labels on a log axis.

    Matplotlib's log formatter writes each tick as $\\mathdefault{10^{-2}}$.
    That wrapper renders in the TEXT font but, unlike ordinary text, without
    matplotlib's font-fallback chain, and mathtext rewrites the hyphen as
    U+2212 MINUS SIGN.  Noto Sans has no U+2212, so every decade below 1 came
    out as a tofu box while plain text containing the same character was
    fine.  Writing the decades as ordinary numbers sidesteps the wrapper
    entirely and reads better at this size than exponent notation.
    """
    from matplotlib.ticker import FuncFormatter, NullFormatter
    axis = ax.xaxis if which == "x" else ax.yaxis
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def style(fig):
    setup_style()
    fig.set_facecolor(matplotlib.rcParams["figure.facecolor"])


def _blank(fig, msg):
    style(fig)
    fig.clear()
    ax = fig.add_subplot(111)
    ax.axis("off")
    ax.text(0.5, 0.5, msg, ha="center", va="center", fontsize=11,
            color="0.35", wrap=True)
    return fig


# --------------------------------------------------------------- stereonet
def _net(ax, title=""):
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.18, 1.18)
    ax.set_ylim(-1.18, 1.26)
    ax.add_patch(Circle((0, 0), 1.0, fc="none", ec="k", lw=1.2, zorder=6))
    for a in range(0, 360, 10):
        r0 = 0.97 if a % 90 else 0.93
        t = a * D2R
        ax.plot([r0 * math.sin(t), math.sin(t)],
                [r0 * math.cos(t), math.cos(t)], "k-", lw=0.6, zorder=6)
    for lab, (dx, dy) in {"N": (0, 1.07), "E": (1.07, 0),
                          "S": (0, -1.10), "W": (-1.07, 0)}.items():
        ax.text(dx, dy, lab, ha="center", va="center", fontsize=9,
                weight="bold")
    if title:
        ax.set_title(title, fontsize=10, pad=8)


def _pole(dip, ddir):
    plunge = 90.0 - np.asarray(dip, float)
    trend = (np.asarray(ddir, float) + 180.0) % 360.0
    r = np.sqrt(2.0) * np.sin((90.0 - plunge) * D2R / 2.0)
    return r * np.sin(trend * D2R), r * np.cos(trend * D2R)


def _daylight(psi_f, alpha_f, n=361):
    b = np.linspace(-89.9, 89.9, n)
    psi = np.degrees(np.arctan(np.tan(psi_f * D2R) * np.cos(b * D2R)))
    return _pole(psi, alpha_f + b)


def _friction_circle(phi):
    """Pole-plot locus of planes dipping exactly phi."""
    t = np.linspace(0, 2 * np.pi, 361)
    r = np.sqrt(2.0) * np.sin((90.0 - (90.0 - phi)) * D2R / 2.0)
    return r * np.sin(t), r * np.cos(t)


def plot_stereonet_M(fig, res):
    """Mobilisation ratio contoured over every orientation."""
    sw = res.get("sweep")
    if not sw:
        return _blank(fig, "No orientation sweep in these results.")
    style(fig)
    fig.clear()
    p = res["params"]
    P = pal()
    ax = fig.add_subplot(111)
    _net(ax)

    M = np.array(sw["M"], float)
    M = np.where(np.isfinite(M), M, np.nan)
    Mc = np.clip(M, 0, 2.0)
    X, Y = sw["X"], sw["Y"]
    # diverging about the only value of M that means anything on its own
    levels = np.concatenate([np.linspace(0, 1.0, 21),
                             np.linspace(1.0, 2.0, 21)[1:]])
    cf = ax.contourf(X, Y, Mc, levels=levels, cmap=P["cmap_div"],
                     norm=TwoSlopeNorm(vmin=0.0, vcenter=1.0, vmax=2.0),
                     extend="max", zorder=1)
    cs = ax.contour(X, Y, M, levels=[1.0], colors=[P["accent"]],
                    linewidths=2.0, zorder=5)
    if cs.levels.size:
        lbl = ax.clabel(cs, fmt={1.0: "M = 1"}, fontsize=8)
        for t in lbl:                       # dark red on orange is unreadable
            t.set_color("black")
            t.set_bbox(dict(boxstyle="round,pad=0.13", fc="white",
                            ec="none", alpha=0.85))
    # light guide contours inside the stable half, dark ones above 1
    for lv in (0.25, 0.5, 0.75):
        ax.contour(X, Y, M, levels=[lv], colors=["white"], linewidths=0.6,
                   alpha=0.6, zorder=4)
    for lv in (1.25, 1.5, 1.75):
        if np.nanmax(M) > lv:
            ax.contour(X, Y, M, levels=[lv], colors=["0.15"], linewidths=0.6,
                       alpha=0.6, zorder=4)

    dx, dy = _daylight(p["psi_f"], p["alpha_f"])
    ax.plot(dx, dy, "--", color="white", lw=2.2, zorder=7)
    ax.plot(dx, dy, "--", color="k", lw=1.2, zorder=7, label="daylight envelope")
    fx, fy = _friction_circle(p["phi_b"])
    ax.plot(fx, fy, ":", color="k", lw=1.4, zorder=7,
            label=f"conventional friction circle, {p['phi_b']:.0f}°")

    for i, s in enumerate(res["sets"]):
        px, py = _pole(s["dip"], s["dip_dir"])
        ax.plot(px, py, "o", ms=9, mfc="white", mec="k", mew=1.4, zorder=9)
        ax.text(px, py, str(i + 1), ha="center", va="center", fontsize=7.5,
                zorder=10)
    fxp, fyp = _pole(p["psi_f"], p["alpha_f"])
    ax.plot(fxp, fyp, "s", ms=8, mfc=P["accent"], mec="k", mew=1.0, zorder=9)
    ax.text(fxp, fyp - 0.09, "face", ha="center", fontsize=7.5, zorder=10)

    cb = fig.colorbar(cf, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("mobilisation ratio  M", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    handles = [Line2D([], [], ls="--", color="k", lw=1.2,
                      label="daylight envelope"),
               Line2D([], [], ls=":", color="k", lw=1.4,
                      label=f"friction circle ({p['phi_b']:.0f}°)"),
               Line2D([], [], ls="none", marker="o", mfc="white", mec="k",
                      label="discontinuity set")]
    # only advertise the M = 1 locus when one actually exists on this net
    if np.nanmax(M) > 1.0:
        handles.insert(2, Line2D([], [], color=P["accent"], lw=2.0,
                                 label="M = 1"))
    ax.legend(handles=handles, fontsize=7.4, loc="lower left",
              bbox_to_anchor=(-0.20, -0.09), frameon=False,
              handlelength=2.4)
    st = sw["stats"]
    fig.suptitle("Mobilisation ratio over all orientations", fontsize=11,
                 y=0.985)
    fig.text(0.5, 0.945,
             "poles, lower hemisphere equal area     "
             f"largest M {st['M_max']:.2f} at "
             f"{st['M_max_dip']:.0f}/{st['M_max_dir']:.0f}     "
             f"M exceeds 1 over {100*st['frac_M_gt1']:.1f}% of orientations",
             ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 0.93))
    return fig


def plot_stereonet_kin(fig, res):
    """Kinematic feasibility and the combined index, side by side."""
    sw = res.get("sweep")
    if not sw:
        return _blank(fig, "No orientation sweep in these results.")
    style(fig)
    fig.clear()
    p = res["params"]
    P = pal()
    X, Y = sw["X"], sw["Y"]

    for i, (Z, ttl, lab, lv) in enumerate([
            (np.array(sw["K"], float), "Kinematic feasibility  K",
             "K   (0 = not free, 1 = free)", np.linspace(0, 1, 21)),
            (np.array(sw["SKI"], float), "Stress-modified kinematic index",
             "SKI  (0 to 100)", np.linspace(0, 100, 21))]):
        ax = fig.add_subplot(1, 2, i + 1)
        _net(ax, ttl)
        cf = ax.contourf(X, Y, Z, levels=lv, cmap=P["cmap"], zorder=1)
        dx, dy = _daylight(p["psi_f"], p["alpha_f"])
        ax.plot(dx, dy, "--", color="white", lw=2.0, zorder=7)
        ax.plot(dx, dy, "--", color="k", lw=1.0, zorder=7)
        for j, s in enumerate(res["sets"]):
            px, py = _pole(s["dip"], s["dip_dir"])
            ax.plot(px, py, "o", ms=8, mfc="white", mec="k", mew=1.3, zorder=9)
            ax.text(px, py, str(j + 1), ha="center", va="center", fontsize=7,
                    zorder=10)
        cb = fig.colorbar(cf, ax=ax, fraction=0.046, pad=0.03,
                          orientation="horizontal")
        cb.set_label(lab, fontsize=8.5)
        cb.ax.tick_params(labelsize=7.5)
    st = sw["stats"]
    fig.suptitle(f"Feasible over {100*st['frac_feasible']:.1f}% of orientations;"
                 f"  kinematically free and M above 1 over {100*st['frac_critical']:.1f}%",
                 fontsize=10, y=0.97)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return fig


# ------------------------------------------------------------ stress state
def plot_stress(fig, res):
    """Mohr circles with the discontinuities marked, and the stress polygon."""
    style(fig)
    fig.clear()
    st, p, P = res["stress"], res["params"], pal()
    s1, s2, s3 = st["sigma1"], st["sigma2"], st["sigma3"]

    # ---- Mohr
    ax = fig.add_subplot(1, 2, 1)
    th = np.linspace(0, np.pi, 200)
    for a, b, lw in [(s1, s3, 1.6), (s1, s2, 1.0), (s2, s3, 1.0)]:
        c, r = 0.5 * (a + b), 0.5 * (a - b)
        ax.plot(c + r * np.cos(th), r * np.sin(th), "-", color="k", lw=lw)
    xmax = s1 * 1.15
    ax.plot([0, xmax], [0, p["mu"] * xmax], "--", color=P["accent"], lw=1.3,
            label=f"crustal friction, $\\mu$ = {p['mu']:g}")
    for i, s in enumerate(res["sets"]):
        if not np.isfinite(s["sigma_n_eff"]):
            continue
        ax.plot(s["sigma_n_eff"], s["tau"], "o", ms=8, mfc=P["series"][i % 6],
                mec="k", mew=1.0, zorder=5)
        ax.annotate(f" {i+1}", (s["sigma_n_eff"], s["tau"]), fontsize=8)
        if np.isfinite(s["phi_mob"]):
            xs = np.linspace(0, xmax, 50)
            ax.plot(xs, xs * math.tan(s["phi_mob"] * D2R), "-",
                    color=P["series"][i % 6], lw=0.9, alpha=0.75)
    ax.set_xlabel("effective normal stress  $\\sigma'_n$  (MPa)", fontsize=9)
    ax.set_ylabel("shear stress  $\\tau$  (MPa)", fontsize=9)
    ax.set_title("Mohr circles and the discontinuity points", fontsize=10)
    _grid(ax)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, max(0.62 * (s1 - s3), max((s["tau"] for s in res["sets"]),
                                             default=0.1) * 1.4))
    ax.legend(fontsize=7.6, frameon=False, loc="upper left")
    ax.tick_params(labelsize=8)

    # ---- stress polygon
    ax = fig.add_subplot(1, 2, 2)
    Sv, q = st["Sv"], st["q_limit"]
    lo, hi = Sv / q, Sv * q
    ax.add_patch(Polygon([[lo, lo], [Sv, lo], [hi, Sv], [hi, hi], [Sv, Sv],
                          [lo, lo]], closed=True, fc=P["face"], ec="k",
                         lw=1.2, zorder=1))
    ax.plot([lo, hi], [lo, hi], "-", color="0.5", lw=0.8)
    ax.axvline(Sv, color="0.5", lw=0.8, ls=":")
    ax.axhline(Sv, color="0.5", lw=0.8, ls=":")
    kk = (st["SH"] + st["Sh"]) / (2 * Sv) if Sv else 1.0
    xs = np.linspace(lo, hi, 50)
    ax.plot(xs, 2 * kk * Sv - xs, "--", color=P["accent2"], lw=1.2,
            label=f"Sheorey constraint, k = {kk:.3f}")
    ax.plot(st["Sh"], st["SH"], "*", ms=16, mfc=P["accent"], mec="k", mew=1.0,
            zorder=6, label="adopted state")
    for lab, x, y in [("NF", lo + (Sv - lo) * .45, lo + (Sv - lo) * .25),
                      ("SS", lo + (Sv - lo) * .55, Sv + (hi - Sv) * .30),
                      ("RF", Sv + (hi - Sv) * .40, Sv + (hi - Sv) * .70)]:
        ax.text(x, y, lab, fontsize=9, color="0.35", ha="center")
    ax.set_xlabel("$S_{hmin}$  (MPa)", fontsize=9)
    ax.set_ylabel("$S_{Hmax}$  (MPa)", fontsize=9)
    ax.set_title("Stress polygon: every admissible state", fontsize=10)
    ax.set_aspect("equal")
    _grid(ax)
    ax.legend(fontsize=7.6, frameon=False, loc="upper left")
    ax.tick_params(labelsize=8)
    ok = "admissible" if st["admissible"] else "NOT ADMISSIBLE"
    fig.suptitle(f"$\\sigma_1$ = {s1:.3f},  $\\sigma_2$ = {s2:.3f},  "
                 f"$\\sigma_3$ = {s3:.3f} MPa      ratio {st['adm_ratio']:.3f} "
                 f"against limit {q:.3f}  —  {ok} "
                 f"({st['utilisation']:.1f}% used)", fontsize=10, y=0.97)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig


# ---------------------------------------------------------------- friction
def plot_friction(fig, res):
    """The Barton envelope, with each discontinuity's operating point."""
    style(fig)
    fig.clear()
    fp, p, P = res["friction"], res["params"], pal()
    ax = fig.add_subplot(1, 2, 1)
    s = np.logspace(-2.2, 2.0, 400)
    phi = np.minimum(fp["phi_r"] + fp["JRC_n"] * np.log10(fp["JCS_n"] / s),
                     p["phi_cap"])
    ax.plot(s, phi, "-", color="k", lw=2.0)
    ax.axhline(fp["phi_r"], color="0.5", lw=0.9, ls=":")
    ax.text(s[0] * 1.2, fp["phi_r"] + 0.8, "$\\phi_r$ = "
            f"{fp['phi_r']:.2f}°", fontsize=8, color="0.35")
    ax.axhline(p["phi_cap"], color="0.5", lw=0.9, ls="--")
    ax.text(s[0] * 1.2, p["phi_cap"] - 2.6, f"cap {p['phi_cap']:.0f}°",
            fontsize=8, color="0.35")
    ax.axvspan(fp["valid_lo"], fp["valid_hi"], color=P["face"], zorder=0)
    ax.text(math.sqrt(fp["valid_lo"] * fp["valid_hi"]), p["phi_cap"] + 2.0,
            "range of strict validity", fontsize=7.6, ha="center",
            color="0.3")
    for i, js in enumerate(res["sets"]):
        if not np.isfinite(js["phi_mob"]):
            continue
        ax.plot([js["sigma_n_eff"]], [js["phi_mob"]], "o", ms=9,
                mfc=P["series"][i % 6], mec="k", mew=1.0, zorder=5)
        ax.annotate(f"{i+1}  {js['name']}",
                    (js["sigma_n_eff"], js["phi_mob"]),
                    textcoords="offset points",
                    xytext=(14, 24 - 17 * (i % 3)), fontsize=7.6,
                    arrowprops=dict(arrowstyle="-", lw=0.6, color="0.5"))
    ax.set_xscale("log")
    _log_ticks(ax, "x")
    ax.set_xlabel("effective normal stress  $\\sigma'_n$  (MPa)", fontsize=9)
    ax.set_ylabel("mobilised friction angle  $\\phi_{mob}$  (deg)", fontsize=9)
    ax.set_ylim(0, p["phi_cap"] + 6)
    _grid(ax, which="both")
    ax.set_title("Barton criterion for this joint surface", fontsize=10)
    ax.tick_params(labelsize=8)

    # ---- the decade rule, and strength envelope
    ax = fig.add_subplot(1, 2, 2)
    smax = max(3.0, max((j["sigma_n_eff"] for j in res["sets"]
                         if np.isfinite(j["sigma_n_eff"])), default=3.0) * 1.4)
    sx = np.linspace(1e-3, smax, 300)
    ph = np.minimum(fp["phi_r"] + fp["JRC_n"] * np.log10(fp["JCS_n"] / sx),
                    p["phi_cap"])
    ax.plot(sx, sx * np.tan(ph * D2R), "-", color="k", lw=2.0,
            label="Barton peak strength")
    ax.plot(sx, sx * math.tan(p["phi_b"] * D2R), "--", color=P["accent"],
            lw=1.3, label=f"fixed $\\phi$ = {p['phi_b']:.0f}° (conventional)")
    ax.plot(sx, sx * math.tan(fp["phi_r"] * D2R), ":", color="0.45", lw=1.2,
            label=f"residual, $\\phi_r$ = {fp['phi_r']:.1f}°")
    for i, js in enumerate(res["sets"]):
        if not np.isfinite(js["sigma_n_eff"]):
            continue
        ax.plot([js["sigma_n_eff"]], [js["tau"]], "o", ms=9,
                mfc=P["series"][i % 6], mec="k", mew=1.0, zorder=5)
        ax.plot([js["sigma_n_eff"], js["sigma_n_eff"]],
                [js["tau"], js["strength"]], "-", color=P["series"][i % 6],
                lw=0.9, alpha=0.7)
        ax.annotate(f"  {i+1}", (js["sigma_n_eff"], js["tau"]), fontsize=8)
    ax.set_xlabel("effective normal stress  $\\sigma'_n$  (MPa)", fontsize=9)
    ax.set_ylabel("shear strength and demand  (MPa)", fontsize=9)
    ax.set_xlim(0, smax)
    ax.set_ylim(0, None)
    _grid(ax)
    ax.legend(fontsize=7.4, frameon=False, loc="upper left")
    ax.set_title("Available strength against demand", fontsize=10)
    ax.tick_params(labelsize=8)
    fig.suptitle(f"JRC$_n$ = {fp['JRC_n']:.3f},   JCS$_n$ = {fp['JCS_n']:.2f} MPa,"
                 f"   every tenfold rise in $\\sigma'_n$ costs "
                 f"{fp['decade_cost']:.2f}°", fontsize=10, y=0.97)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig


# ----------------------------------------------------------- face profile
def plot_geometry(fig, res):
    """The model section: the cut, the hillside, and the one depth at
    which the ambient regional tensor is evaluated.

    There is a single evaluation point.  Earlier versions drew a line of
    sampling stations down the face; no such stations exist, because no
    quantity is computed at or behind the face.
    """
    prof = None
    style(fig)
    fig.clear()
    p, P = res["params"], pal()
    ax = fig.add_subplot(111)
    H = p["H_cut"]
    run = H / math.tan(max(p["psi_f"], 1.0) * D2R)
    s = math.tan(p["beta"] * D2R)
    L = 4.0 * H
    xs = np.array([-L, 0.0, run, run + L])
    zs = np.array([L * s, 0.0, -H, -H - L * s])
    ax.plot(xs, zs, "-", color="k", lw=1.8)
    ax.fill_between(xs, zs, zs.min() - 2 * H, color=P["face"], zorder=0)
    if prof:
        for st in prof["stations"]:
            ax.plot(st["x"], st["z"], "o", ms=4, mfc=P["accent"], mec="k",
                    mew=0.6, zorder=5)
        ax.plot([], [], "o", ms=5, mfc=P["accent"], mec="k",
                label="sampling stations")
    ax.annotate("", xy=(run + 0.6 * H, -H), xytext=(run + 0.6 * H, 0),
                arrowprops=dict(arrowstyle="<->", lw=1.0))
    ax.text(run + 0.7 * H, -H / 2, f"$H_{{cut}}$ = {H:g} m", fontsize=9,
            va="center")
    ax.text(-L * 0.75, L * s * 0.75, f"hillside $\\beta$ = {p['beta']:g}°",
            fontsize=9)
    ax.text(run * 0.5 - 0.4 * H, -H * 0.5, f"face\n$\\psi_f$ = {p['psi_f']:g}°",
            fontsize=9, ha="right")
    ax.set_aspect("equal")
    ax.set_xlabel("distance along the section  (m)", fontsize=9)
    ax.set_ylabel("elevation relative to the crest  (m)", fontsize=9)
    _t = ("Section geometry. Depth below the pre-excavation hillside is "
          "what sets the stress;\nthere is no solved domain in the closed "
          "form")
    ax.set_title(_t, fontsize=10)
    _grid(ax)
    ax.tick_params(labelsize=8)
    if prof:
        ax.legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout()
    return fig


# ------------------------------------------------------------- sensitivity
def plot_tornado(fig, res):
    sens = res.get("sens")
    if not sens or not sens["rows"]:
        return _blank(fig, "The sensitivity study was not computed.")
    style(fig)
    fig.clear()
    P = pal()
    ax = fig.add_subplot(111)
    rows = list(reversed(sens["rows"]))
    base = sens["base"]
    lows = []
    for i, r in enumerate(rows):
        a, b = min(r["M_lo"], r["M_hi"]), max(r["M_lo"], r["M_hi"])
        ax.barh(i, b - a, left=a, height=0.62, color=P["face"], ec="k", lw=0.8)
        ax.plot([r["M_lo"]], [i], marker="|", ms=12, color="k", mew=1.6)
        ax.text(b + 0.012, i, f"{b:.3f}", va="center", fontsize=7.4)
        lows.append((a, i))
    # The low-end label sits outside the bar, which collides with the y-axis
    # tick text whenever a bar reaches the left edge. Put those few inside.
    lo_lim = min(a for a, _ in lows)
    span = max(r["M_hi"] for r in rows) - lo_lim
    for a, i in lows:
        if a - lo_lim < 0.08 * span:
            ax.text(a + 0.012, i, f"{a:.3f}", va="center", ha="left",
                    fontsize=7.4)
        else:
            ax.text(a - 0.012, i, f"{a:.3f}", va="center", ha="right",
                    fontsize=7.4)
    ax.axvline(base, color="k", lw=1.6)
    ax.axvline(1.0, color=P["accent"], lw=1.2, ls="--")
    ax.text(1.0, len(rows) - 0.3, " slip", color=P["accent"], fontsize=8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{r['label']}   {r['lo']:g} to {r['hi']:g}"
                        for r in rows], fontsize=8)
    ax.set_xlabel("mobilisation ratio  M", fontsize=9)
    ax.set_title(f"One input at a time, everything else held fixed "
                 f"(baseline M = {base:.3f})", fontsize=10)
    ax.tick_params(axis="x", labelsize=8)
    _grid(ax, axis="x")
    fig.tight_layout()
    return fig


def plot_mc(fig, res):
    mc = res.get("mc")
    if not mc:
        return _blank(fig, "The Monte Carlo analysis was not computed.")
    style(fig)
    fig.clear()
    P = pal()
    ax = fig.add_subplot(1, 2, 1)
    M = mc["M"]
    if not len(M): return _blank(fig, "No finite compressive samples")
    hi = float(np.percentile(M, 99.5))
    ax.hist(M, bins=100, range=(0, max(1.6, hi)), color=P["face"],
            ec="0.35", lw=0.3)
    for q, lab in [(mc["p5"], "P5"), (mc["p50"], "P50"), (mc["p95"], "P95")]:
        ax.axvline(q, color="k", lw=0.9, ls=":")
    ax.axvline(1.0, color=P["accent"], lw=1.6)
    yt = ax.get_ylim()[1]
    ax.annotate("", xy=(mc["p5"], yt * 0.92), xytext=(mc["p95"], yt * 0.92),
                arrowprops=dict(arrowstyle="<->", lw=0.9))
    ax.text((mc["p5"] + mc["p95"]) / 2, yt * 0.945,
            f"90% of samples: {mc['p5']:.2f} to {mc['p95']:.2f}",
            ha="center", fontsize=8)
    ax.text(1.02, yt * 0.55, f"all finite\nP(M > 1) = {100*mc['p_gt1']:.1f}%",
            fontsize=8.5, color=P["accent"])
    ax.set_xlabel("mobilisation ratio  M", fontsize=9)
    ax.set_ylabel("samples", fontsize=9)
    ax.set_title(f"{mc['n']} realisations of the full chain", fontsize=10)
    ax.tick_params(labelsize=8)

    ax = fig.add_subplot(1, 2, 2)
    sh = mc["shares"][:8][::-1]
    if sh:
        ax.barh(range(len(sh)), [s[1] for s in sh], height=0.6,
                color=P["face"], ec="k", lw=0.8)
        ax.set_yticks(range(len(sh)))
        ax.set_yticklabels([s[0] for s in sh], fontsize=8)
        for i, s in enumerate(sh):
            ax.text(s[1] + 1.2, i, f"{s[1]:.1f}%", va="center", fontsize=7.6)
        ax.set_xlim(0, 105)
    ax.set_xlabel("variance-reduction diagnostic (%)", fontsize=9)
    ax.set_title("Where the spread comes from", fontsize=10)
    ax.tick_params(axis="x", labelsize=8)
    fig.suptitle(f"{mc['set']}:   M = {mc['mean']:.3f} ± {mc['sd']:.3f}"
                 f"   (coefficient of variation "
                 f"{100*mc['sd']/max(mc['mean'],1e-9):.0f}%)",
                 fontsize=10, y=0.97)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return fig


def plot_tensor(fig, res):
    """The six components, and the principal directions on a net."""
    style(fig)
    fig.clear()
    st, P = res["stress"], pal()
    sg = st["sigma"]
    ax = fig.add_subplot(1, 2, 1)
    labs = ["$\\sigma_{xx}$", "$\\sigma_{yy}$", "$\\sigma_{zz}$",
            "$\\sigma_{xy}$", "$\\sigma_{xz}$", "$\\sigma_{yz}$"]
    vals = [sg[0, 0], sg[1, 1], sg[2, 2], sg[0, 1], sg[0, 2], sg[1, 2]]
    ax.bar(range(6), vals, color=P["face"], ec="k", lw=0.9)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.03 * max(vals), f"{v:.3f}", ha="center", fontsize=8)
    ax.set_xticks(range(6))
    ax.set_xticklabels(labs, fontsize=10)
    ax.set_ylabel("stress  (MPa)", fontsize=9)
    ax.set_title("The six independent components, east–north–up",
                 fontsize=10)
    _grid(ax, axis="y")
    ax.tick_params(labelsize=8)

    ax = fig.add_subplot(1, 2, 2)
    _net(ax, "Principal directions")
    marks = ["o", "s", "^"]
    for i, pr in enumerate(st["principals"]):
        plunge, trend = pr["plunge"], pr["trend"]
        r = np.sqrt(2.0) * math.sin((90.0 - plunge) * D2R / 2.0)
        x, y = r * math.sin(trend * D2R), r * math.cos(trend * D2R)
        ax.plot(x, y, marks[i], ms=11, mfc=P["series"][i], mec="k", mew=1.1,
                zorder=8, label=f"$\\sigma_{i+1}$ = {pr['magnitude']:.3f} MPa"
                                f"   {trend:.0f}/{plunge:.0f}")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(-0.15, 1.12),
              frameon=False)
    fig.suptitle(f"$I_1$ = {st['I1']:.4f} MPa,   $I_2$ = {st['I2']:.4f} MPa²,"
                 f"   $I_3$ = {st['I3']:.4f} MPa³,   von Mises "
                 f"{st['von_mises']:.4f} MPa", fontsize=9.5, y=0.97)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return fig


# ------------------------------------------------------------------ index
PLOTS = [
    ("Stereonet — M", plot_stereonet_M),
    ("Stereonet — kinematics", plot_stereonet_kin),
    ("Stress state", plot_stress),
    ("Stress tensor", plot_tensor),
    ("Friction", plot_friction),
    ("Section geometry", plot_geometry),
    ("Sensitivity", plot_tornado),
    ("Monte Carlo", plot_mc),
]


# =====================================================================
#  sika_report.py
# =====================================================================

W = 78


def _rule(ch="-"):
    return ch * W


def _h(title):
    return f"\n{_rule('=')}\n{title}\n{_rule('=')}"


def _row(label, value, unit="", note=""):
    if isinstance(value, float):
        if not np.isfinite(value):
            v = "   —   "
        elif abs(value) >= 1e5 or (value != 0 and abs(value) < 1e-4):
            v = f"{value:.4e}"
        else:
            v = f"{value:.6f}".rstrip("0").rstrip(".")
    else:
        v = str(value)
    s = f"  {label:<36s} {v:>16s} {unit:<10s}"
    return s + (f" {note}" if note else "")


def text_report(res):
    """The complete numerical output, as plain text."""
    p, st, fp = res["params"], res["stress"], res["friction"]
    L = []
    a = L.append

    a("STRESS-INTEGRATED KINEMATIC ANALYSIS")
    a(f"SIKA version {res['version']}        {res['timestamp']}")
    a(_rule())
    a(f"  Project : {p['project_name']}")
    if p.get("analyst"):
        a(f"  Analyst : {p['analyst']}")
    if p.get("notes"):
        a(f"  Notes   : {p['notes']}")

    if res["warnings"]:
        a(_h("WARNINGS"))
        for w in res["warnings"]:
            a(f"  ! {w}")

    # ---------------------------------------------------------- inputs
    a(_h("1   INPUTS"))
    a("  Site and geometry")
    a(_row("Unit weight, gamma", p["gamma"], "kN/m3"))
    a(_row("Cut height, H_cut", p["H_cut"], "m"))
    a(_row("Face dip, psi_f", p["psi_f"], "deg"))
    a(_row("Face dip direction, alpha_f", p["alpha_f"], "deg"))
    a(_row("Hillside angle, beta", p["beta"], "deg"))
    a(_row("Reference depth, z", p["z_ref"], "m"))
    # Which of the three bounds on the stress ratio is actually active is
    # the single most useful diagnostic in the report: a site governed by
    # the imposed cap is one where the stress has been bounded by
    # judgement rather than estimated from the rock.
    try:
        _zq, _z1, _Eh = sheorey_band(p)
        _kraw = sk.sheorey_k(_Eh, p["z_ref"])
        _lo, _hi = admissible_k(p["R"], p["regime"], p["mu"])
        if _kraw <= min(float(_hi), float(p["k_cap"])):
            _bind = f"Sheorey ({_kraw:.3f})"
        elif float(p["k_cap"]) < float(_hi):
            _bind = f"imposed cap ({p['k_cap']:.2f}; Sheorey gave {_kraw:.2f})"
        else:
            _bind = f"frictional ceiling ({float(_hi):.2f}; Sheorey gave {_kraw:.2f})"
        a(_row("Stress ratio bounded by", 0.0, "", _bind))
    except Exception:
        pass
    a(_row("Reference depth", p["z_ref"], "m",
           f"({DEPTH_MULTIPLE:g} x H_cut)"))
    a("")
    a("  Rock mass")
    a(_row("Geological Strength Index", p["GSI"], "-"))
    a(_row("Regional disturbance, D_regional",
           float(p.get("D_regional", 0.0)), "-",
           "enters the ambient tensor through E_rm"))
    a(_row("Near-face disturbance, D", p["D"], "-",
           "(0 is correct for the ambient field)"))
    a(_row("Poisson's ratio", p["nu"], "-"))
    a("")
    a("  Stress")
    a(_row("Faulting regime", C.REGIME_NAME[p["regime"]]))
    a(_row("Stress ratio, R", p["R"], "-"))
    a(_row("Azimuth of S_Hmax, alpha_H", p["alpha_H"], "deg"))
    a(_row("Crustal fault friction, mu", p["mu"], "-"))
    a(_row("Cap on k", p["k_cap"], "-"))
    a(_row("Measured k override", p.get("k_override", 0.0), "-",
           "off" if not p.get("k_override", 0.0) else "Sheorey bypassed"))
    a(_row("Pore pressure, u", p["u"], "MPa"))
    a("")
    a("  Joint surface")
    a(_row("Basic friction angle, phi_b", p["phi_b"], "deg"))
    a(_row("Schmidt rebound, wet wall, r", p["r_wet"], "-"))
    a(_row("Schmidt rebound, dry sawn, R(L)", p["R_dry"], "-"))
    a(_row("Laboratory roughness, JRC0", p["JRC0"], "-"))
    a(_row("Block length, L_n", p["L_n"], "m"))
    a(_row("Reference length, L_0", p["L_0"], "m"))
    a(_row("Cap on phi_mob", p["phi_cap"], "deg"))

    # ------------------------------------------------------ stress chain
    a(_h("2   STRESS CHAIN"))
    a("  Stage 1a   vertical stress")
    a(_row("sigma_v = gamma z / 1000", st["Sv"], "MPa"))
    a("")
    a("  Stage 1b   rock-mass stiffness and the stress ratio")
    a(_row("E_rm, Hoek & Diederichs", st["E_rm"], "MPa"))
    a(_row("E_h used", st["E_h"], "GPa"))
    if st.get("k_override", 0.0) > 0:
        a(_row("k, supplied measurement", st["k_raw"], "-"))
        a(_row("E_h equivalent to that k", st["E_h_k"], "GPa",
               "carries the depth trend only"))
    else:
        a(_row("k, Sheorey, uncapped", st["k_raw"], "-"))
    a(_row("k used", st["k"], "-",
           "CAPPED" if st["k_capped"] else ""))
    _req = {"NF": ("k <= 1", "sigma_v must be sigma_1"),
            "SS": ("k near 1", "sigma_v must be sigma_2; exactly 1 if R = 0.5"),
            "RF": ("k >= 1", "sigma_v must be sigma_3")}[p["regime"]]
    a(_row(f"{p['regime']} regime requires", _req[0], "-", _req[1]))
    a(_row("depth at which the cap releases", st["z_cap"], "m"))
    a(_row("dk/dz at the reference depth", st["dkdz"], "1/m"))
    a("")
    a("  Stage 1c   division of the horizontal stress")
    a(_row("S_Hmax", st["SH"], "MPa"))
    a(_row("S_hmin", st["Sh"], "MPa"))
    a(_row("sum, against 2 k sigma_v", st["SH"] + st["Sh"], "MPa",
           f"(2k sigma_v = {2*st['k']*st['Sv']:.6f})"))
    if not st["split_ok"]:
        a(f"  ! the division failed: {st['split_msg']}")
    a("")
    a("  Stage 1d   frictional admissibility")
    a(_row("sigma_1 / sigma_3", st["adm_ratio"], "-"))
    a(_row("Sibson limit for this mu", st["q_limit"], "-"))
    a(_row("utilisation of crustal strength", st["utilisation"], "%"))
    a(_row("fault friction angle, phi_f", st["phi_f"], "deg"))
    a(_row("optimum fault dip, beta_opt", st["beta_opt"], "deg"))
    a(_row("mu this state would require", st["mu_needed"], "-"))
    a(f"  VERDICT: the stress state is "
      f"{'ADMISSIBLE' if st['admissible'] else 'NOT ADMISSIBLE — revise the inputs'}")
    a("")
    a("  Stage 1e   the assembled ambient tensor, east-north-up, MPa")
    sg = st["sigma"]
    for i in range(3):
        a("        [ " + "  ".join(f"{sg[i,j]:10.6f}" for j in range(3)) + " ]")
    a("")
    a(_row("I1  = trace", st["I1"], "MPa"))
    a(_row("I2", st["I2"], "MPa2"))
    a(_row("I3  = determinant", st["I3"], "MPa3"))
    a(_row("mean stress", st["mean_stress"], "MPa"))
    a(_row("J2 of the deviator", st["J2"], "MPa2"))
    a(_row("von Mises equivalent", st["von_mises"], "MPa"))
    a("")
    a("  Principal stresses       magnitude (MPa)    trend/plunge (deg)")
    for i, pr in enumerate(st["principals"]):
        a(f"        sigma_{i+1}            {pr['magnitude']:12.6f}"
          f"        {pr['trend']:6.1f} / {pr['plunge']:5.1f}")
    a("")
    a(_row("locked-in horizontal term", st["locked_in"], "MPa",
           "(survives as z -> 0)"))
    a(_row("screening number N = 7E_h/H_cut", st["screening_N"], "-",
           _screen(st["screening_N"])))

    # ----------------------------------------------------------- friction
    a(_h("3   FRICTION MODEL"))
    a(_row("residual angle, phi_r", fp["phi_r"], "deg"))
    a(_row("JCS0 from rebound", fp["JCS0"], "MPa"))
    a(_row("block length ratio L_n/L_0", fp["scale_ratio"], "-"))
    a(_row("JRC exponent", fp["jrc_exp"], "-"))
    a(_row("JCS exponent", fp["jcs_exp"], "-"))
    a(_row("JRC_n, scale corrected", fp["JRC_n"], "-"))
    a(_row("JCS_n, scale corrected", fp["JCS_n"], "MPa"))
    a(_row("cost of one decade of stress", fp["decade_cost"], "deg"))
    a(_row("validity window, lower", fp["valid_lo"], "MPa"))
    a(_row("validity window, upper", fp["valid_hi"], "MPa"))
    a(_row("stress at which phi_mob = phi_r", fp["s_residual"], "MPa"))
    a(_row("stress at which the cap binds", fp["s_cap"], "MPa"))

    # ------------------------------------------------------------- sets
    a(_h("4   DISCONTINUITY SETS, AMBIENT FIELD"))
    a("")
    a(f"  Ambient tensor at {p['z_ref']:.1f} m only; no excavated-face stress is calculated.")

    for i, s in enumerate(res["sets"]):
        a("")
        a(f"  SET {i+1}:  {s['name']}      {s['dip']:.1f} / {s['dip_dir']:.1f}")
        a(_rule())
        a("    Geometry and traction")
        a(_row("unit normal n (E, N, U)",
               "  ".join(f"{v: .6f}" for v in s["n"])))
        a(_row("traction t (E, N, U) MPa",
               "  ".join(f"{v: .6f}" for v in s["traction"])))
        a(_row("|t|", s["t_mag"], "MPa"))
        a(_row("Pythagoras residual", s["pythag_error"], "MPa2",
               "(must be ~1e-16)"))
        a("    Demand")
        a(_row("total normal stress", s["sigma_n"], "MPa"))
        a(_row("effective normal stress", s["sigma_n_eff"], "MPa"))
        a(_row("shear traction, tau", s["tau"], "MPa"))
        a(_row("slip tendency, Ts", s["Ts"], "-"))
        a(_row("shear axis, lower hemisphere",
               f"{s['slip_trend']:.1f} / {s['slip_plunge']:.1f}", "deg"))
        a(_row("departure from the dip line", s["rake_dev"], "deg"))
        a("    Resistance")
        a(_row("roughness term, i_mob", s["i_mob"], "deg"))
        a(_row("mobilised friction, phi_mob", s["phi_mob"], "deg"))
        a(_row("tan phi_mob", s["tan_phi"], "-"))
        a(_row("available strength", s["strength"], "MPa"))
        a(_row("sigma'_n / JCS_n", s["stress_ratio"], "-",
               "inside validity" if s["valid"] else "OUTSIDE validity window"))
        a("    Verdict")
        a(_row("mobilisation ratio, M", s["M"], "-"))
        a(_row("local sliding ratio, 1/M", s["sliding_ratio"], "-"))
        a("        (strength over demand at this point on this plane;\n"
          "         not a limit-equilibrium factor of safety)")
        a(_row("friction angle required", s["phi_required"], "deg"))
        a(_row("planar feasibility, K_planar", s["K_planar"], "-"))
        a(_row("toppling feasibility, K_topple", s["K_topple"], "-"))
        a(_row("SKI (planar)", s["SKI_planar"], "-"))
        a("    K_topple is geometric; optional isolated-element mechanics are reported separately.")
        a(_row("classification field", s["quadrant"]))
        a(_row("Terzaghi scanline weight", s["terzaghi"], "-",
               "capped" if s.get("terzaghi_alpha", 90.0) <= 15.0 + 1e-9
               else ""))
        a(_row("  angle plane to scanline", s.get("terzaghi_alpha",
                                                  float("nan")), "deg"))
        a(_row("pore pressure to reach M = 1", s["u_critical"], "MPa",
               f"({s['u_critical']*1000/9.81:.1f} m head)"
               if np.isfinite(s["u_critical"]) else ""))
        a("    Comparison with conventional analysis")
        a(_row("Ts under gravity alone", s["Ts_gravity"], "-",
               f"(tan {s['dip']:.0f} = {math.tan(s['dip']*C.D2R):.6f})"))
        a(_row("M, gravity + fixed phi_b", s["M_conventional"], "-"))
        a(_row("M, this method", s["M"], "-"))
        a(f"    {_verdict(s)}")

    # ------------------------------------------------------------ sweep
    sw = res.get("sweep")
    if sw:
        a(_h("5   ALL ORIENTATIONS"))
        stt = sw["stats"]
        a(_row("grid step", p["grid_step"], "deg"))
        a(_row("largest M anywhere", stt["M_max"], "-",
               f"at {stt['M_max_dip']:.0f}/{stt['M_max_dir']:.0f}"))
        a(_row("orientations with M above 1 (incl. extrapolation)", 100 * stt["frac_M_gt1"], "%"))
        a(_row("orientations with applicable M >= 1", 100 * stt["frac_valid_M_ge1"], "%"))
        a(_row("kinematically feasible", 100 * stt["frac_feasible"], "%"))
        a(_row("kinematically free AND M above 1", 100 * stt["frac_critical"], "%"))
        a(_row("in tension", 100 * stt["frac_tensile"], "%"))
        a(_row("inside the Barton validity window",
               100 * stt["frac_valid"], "%"))
        if "K_topple" in sw:
            kt = np.asarray(sw["K_topple"], float)
            a(_row("orientations toppling-feasible",
                   100 * float(np.mean(kt > 0.5)), "%"))

    # ------------------------------------------------------ wedge screen
    wd = res.get("wedges")
    if wd:
        a(_h("5b  WEDGE CANDIDATES"))
        rows = [w for w in wd if w["slides"]]
        a(f"  {len(rows)} of {len(wd)} intersections meet daylight and basic friction criteria.")
        a("  Ambient mobilisation on the bounding planes, M_A / M_B (pair order)")
        a("  Angles in degrees. Margins are apparent dip minus plunge and plunge minus basic friction.")
        a("  Pair (A x B)            Plunge   Trend  App.dip  Daylight  Friction       M_A / M_B")
        def plane_m(w, label):
            m = w["M_" + label]
            if not np.isfinite(m):
                return "n/a"
            return f"{m:.3f}" + ("" if w["valid_" + label] else "*")
        for w in rows:
            a(f"  {w['pair']:<22}{w['plunge']:8.1f}{w['trend']:8.1f}"
              f"{w['face_apparent_dip']:9.1f}{w['margin_daylight']:10.1f}"
              f"{w['margin_friction']:10.1f}   {plane_m(w,'A'):>7} / {plane_m(w,'B')}")
        a("  * Outside the Barton-Choubey interval. n/a = undefined mobilisation.")
        a("  Wedge equilibrium is not established.")

    # Local crest-to-toe stress profiles are not part of the current SIKA workflow.

    # ------------------------------------------------------ Monte Carlo
    mc = res.get("mc")
    if mc:
        a(_h("7   UNCERTAINTY"))
        a(f"  {mc['n']} realisations, set '{mc['set']}'")
        a(_row("mean M", mc["mean"], "-"))
        a(_row("standard deviation", mc["sd"], "-"))
        a(_row("coefficient of variation",
               100 * mc["sd"] / max(mc["mean"], 1e-9), "%"))
        a(_row("5th percentile", mc["p5"], "-"))
        a(_row("median", mc["p50"], "-"))
        a(_row("95th percentile", mc["p95"], "-"))
        a(_row("P(M > 1), all finite (incl. extrapolation)", 100 * mc["p_gt1"], "%"))
        a(_row("Within strength interval", 100*mc["frac_retained"], "%"))
        a(_row("P(M > 1), within interval", 100*mc["p_gt1_retained"], "%"))
        a(_row("P(M > 0.8)", 100 * mc["p_gt08"], "%"))
        a(_row("sigma'_n, mean +- sd",
               f"{mc['sigma_n_mean']:.4f} +- {mc['sigma_n_sd']:.4f}", "MPa"))
        a(_row("tau, mean +- sd",
               f"{mc['tau_mean']:.4f} +- {mc['tau_sd']:.4f}", "MPa"))
        a(_row("phi_mob, mean +- sd",
               f"{mc['phi_mean']:.3f} +- {mc['phi_sd']:.3f}", "deg"))
        a("")
        a("  Nonadditive variance-reduction diagnostic")
        for key, pc in mc["shares"]:
            a(f"      {key:<12s} {pc:7.2f} %")

    # ------------------------------------------------------ sensitivity
    sens = res.get("sens")
    if sens:
        a(_h("8   ONE-AT-A-TIME SENSITIVITY"))
        a(f"  Baseline M = {sens['base']:.4f}")
        a(f"    {'input':<30}{'low':>9}{'high':>9}{'M(lo)':>9}"
          f"{'M(hi)':>9}{'span':>9}")
        for r in sens["rows"]:
            a(f"    {r['label']:<30}{r['lo']:9.3g}{r['hi']:9.3g}"
              f"{r['M_lo']:9.4f}{r['M_hi']:9.4f}{r['span']:9.4f}")

    a(_h("8B  OPTIONAL TOPPLING MECHANICS (INDEPENDENT OF AMBIENT STRESS)"))
    a("  No interacting-column or progressive failure analysis; no slope FoS.")
    for row in res.get("toppling", []):
        a(f"  {row['set']}: K_topple={row['K_topple']:.4f}; angular margin={row['angular_margin_deg']:.2f} deg; antidip misalignment={row['antidip_misalignment_deg']:.2f} deg; conventional screen={row['flexural_screen']}")
        for mode in ('block','flexural'):
            a(f"    {mode}: {row[mode+'_status']}")
            if row[mode] is not None:
                for key,value in row[mode].items():
                    a(f"      {key}: {value}")
    a(_h("9   ALL-SET UNCERTAINTY AND SENSITIVITY"))
    for m in res.get("mc_all", []):
        a(f"  {m['set']}: used {m['n_used']}/{m['n']}; nonpositive normal stress {m['n_nonpositive_sigma_n']}; all-finite P(M>1)={m['p_gt1']:.4f}; applicable P(M>1)={m['p_gt1_retained']:.4f}")
    for t in res.get("sens_all", []):
        a(f"  {t['set']}: baseline M={t['base']:.4f}")
        for r in t["rows"]: a(f"    {r['label']}: {r['lo']:.3g} to {r['hi']:.3g}; M={r['M_lo']:.4f} to {r['M_hi']:.4f}")
    a("")
    a(_rule("="))
    a("  Method: Chapter 3, 'Stress-integrated kinematic analysis of rock")
    a("  slopes'.  Key references: Markland (1972); Goodman & Bray (1976);")
    a("  Morris et al. (1996); Barton (1973); Barton & Choubey (1977);")
    a("  Barton & Bandis (1982); Sheorey (1994); Hoek & Diederichs (2006);")
    a("  Anderson (1951); Sibson (1974); Byerlee (1978); Zoback (2007).")
    a(_rule("="))
    return "\n".join(L)


def _screen(N):
    if N > 2:
        return "ambient stress dominates"
    if N < 0.5:
        return "self-weight dominates"
    return "transitional"


def _verdict(s):
    q = s["quadrant"]
    return "=> " + {"I":"Field I: planar-feasible and shear threshold reached", "II":"Field II: planar-feasible, below ambient shear threshold", "III":"Field III: shear threshold reached, planar geometry constrained", "IV":"Field IV: below both screening thresholds"}.get(q, "Indeterminate frictional screening") + "; not a slope stability verdict."

# ---------------------------------------------------------------- CSV out
def write_csv(res, folder, stem="sika"):
    """Write every table as a separate CSV. Returns the list of paths."""
    os.makedirs(folder, exist_ok=True)
    out = []

    def w(name, header, rows):
        path = os.path.join(folder, f"{stem}_{name}.csv")
        with open(path, "w", newline="", encoding="utf-8") as f:
            c = csv.writer(f)
            c.writerow(header)
            c.writerows(rows)
        out.append(path)

    rows = res.get('toppling', [])
    headers = ['set','K_topple','angular_margin_deg','antidip_misalignment_deg','flexural_screen','ambient_M','block_status','flexural_status']
    block_keys = ['weight_kN','normal_kN','downslope_kN','driving_moment_kNm','resisting_moment_kNm','M_rotation','M_base_sliding','rotation_threshold','sliding_threshold']
    flex_keys = ['weight_kN','axial_compression_kN','q_gravity_kN_per_m','root_moment_kNm','bending_direction','tensile_stress_MPa','M_flexural','tensile_threshold']
    w('toppling', headers + ['block_'+k for k in block_keys] + ['flexural_'+k for k in flex_keys],
      [[r.get(k) for k in headers] + [(r['block'] or {}).get(k) for k in block_keys] + [(r['flexural'] or {}).get(k) for k in flex_keys] for r in rows])
    p, st, fp = res["params"], res["stress"], res["friction"]
    w("inputs", ["parameter", "value"],
      [[k, v] for k, v in p.items() if k != "sets"] +
      [[f"set{i+1}", f"{s['name']} {s['dip']}/{s['dip_dir']}"]
       for i, s in enumerate(p["sets"])])

    w("stress_chain", ["quantity", "value", "unit"], [
        ["sigma_v", st["Sv"], "MPa"], ["E_rm", st["E_rm"], "MPa"],
        ["E_h", st["E_h"], "GPa"], ["k_uncapped", st["k_raw"], "-"],
        ["k_used", st["k"], "-"], ["S_Hmax", st["SH"], "MPa"],
        ["S_hmin", st["Sh"], "MPa"], ["sigma_1", st["sigma1"], "MPa"],
        ["sigma_2", st["sigma2"], "MPa"], ["sigma_3", st["sigma3"], "MPa"],
        ["admissibility_ratio", st["adm_ratio"], "-"],
        ["sibson_limit", st["q_limit"], "-"],
        ["utilisation_pct", st["utilisation"], "%"],
        ["I1", st["I1"], "MPa"], ["I2", st["I2"], "MPa2"],
        ["I3", st["I3"], "MPa3"], ["J2", st["J2"], "MPa2"],
        ["von_mises", st["von_mises"], "MPa"],
        ["sigma_xx", st["sigma"][0, 0], "MPa"],
        ["sigma_yy", st["sigma"][1, 1], "MPa"],
        ["sigma_zz", st["sigma"][2, 2], "MPa"],
        ["sigma_xy", st["sigma"][0, 1], "MPa"],
        ["sigma_xz", st["sigma"][0, 2], "MPa"],
        ["sigma_yz", st["sigma"][1, 2], "MPa"],
        ["phi_r", fp["phi_r"], "deg"], ["JCS0", fp["JCS0"], "MPa"],
        ["JRC_n", fp["JRC_n"], "-"], ["JCS_n", fp["JCS_n"], "MPa"],
        ["screening_N", st["screening_N"], "-"]])

    w("sets", ["set", "dip", "dip_dir", "sigma_n", "sigma_n_eff", "tau", "Ts",
               "slip_trend", "slip_plunge", "rake_dev", "i_mob", "phi_mob",
               "strength", "M", "sliding_ratio_1_over_M", "phi_required",
               "K_planar", "K_topple", "SKI_planar", "SKI_topple",
               "field", "valid", "u_critical", "M_conventional"],
      [[s["name"], s["dip"], s["dip_dir"], s["sigma_n"], s["sigma_n_eff"],
        s["tau"], s["Ts"], s["slip_trend"], s["slip_plunge"], s["rake_dev"],
        s["i_mob"], s["phi_mob"], s["strength"], s["M"],
        s["sliding_ratio"],
        s["phi_required"], s["K_planar"], s["K_topple"],
        s["SKI_planar"], s["SKI_topple"], s["quadrant"],
        s["valid"], s["u_critical"], s["M_conventional"]]
       for s in res["sets"]])

    sw = res.get("sweep")
    if sw:
        dips, dirs = sw["dips"], sw["dirs"]
        rows = []
        M, PHI, SN, TAU, K = (sw["M"], sw["PHI"], sw["SIGN"], sw["TAU"],
                              sw["K"])
        for i, dp in enumerate(dips):
            for j, dr in enumerate(dirs):
                rows.append([dp, dr, SN[i, j], TAU[i, j], PHI[i, j],
                             M[i, j], K[i, j], sw["SKI"][i, j]])
        w("orientation_grid",
          ["dip", "dip_dir", "sigma_n_eff", "tau", "phi_mob", "M", "K", "SKI"],
          rows)

    # No topographically corrected profile is exported by the current formulation.

    sens = res.get("sens")
    if sens:
        w("sensitivity", ["input", "low", "high", "M_low", "M_high", "span",
                          "direction"],
          [[r["label"], r["lo"], r["hi"], r["M_lo"], r["M_hi"], r["span"],
            r["direction"]] for r in sens["rows"]])

    mc = res.get("mc")
    if mc:
        w("monte_carlo_summary", ["quantity", "value"],
          [["n", mc["n"]], ["mean", mc["mean"]], ["sd", mc["sd"]],
           ["p5", mc["p5"]], ["p50", mc["p50"]], ["p95", mc["p95"]],
           ["P_M_gt_1_all_finite", mc["p_gt1"]], ["P_M_gt_0.8_all_finite", mc["p_gt08"]],
           ["within_interval_draws", mc["n_retained"]], ["P_M_gt_1_within_interval", mc["p_gt1_retained"]]] +
          [[f"oat_variance_diagnostic_{k}", v] for k, v in mc["shares"]])
        w("monte_carlo_samples", ["M"], [[v] for v in mc["M"]])
    for i, m in enumerate(res.get("mc_all", []), 1):
        w(f"mc_set_{i}_summary", ["quantity","value"], [[k,v] for k,v in m.items() if np.isscalar(v)])
        w(f"mc_set_{i}_samples", ["M"], [[v] for v in m["M"]])
    for i, t in enumerate(res.get("sens_all", []), 1):
        w(f"sensitivity_set_{i}", ["set","input","low","high","M_low","M_high"], [[t["set"],r["label"],r["lo"],r["hi"],r["M_lo"],r["M_hi"]] for r in t["rows"]])
    return out


# (Cross-module aliases sk/C/SA/PL/RP are defined near the top of this
#  file, immediately after the imports.)


# =====================================================================
#  Asking for the inputs at run time
# =====================================================================
#  Every prompt shows the current value in square brackets.  Press Enter
#  to keep it.  Nothing has to be typed to get a complete run: pressing
#  Enter at every prompt reproduces the INPUTS block above exactly.
#
#  The prompts are grouped.  Each group asks first whether to go
#  through it, and that defaults to yes, so Enter walks you through
#  every value.  Answer n to a group heading to leave the whole group
#  alone, or y at the very first question to skip the lot and run.
#
#  Detection is by trying a read, not by testing isatty().  An IDE
#  console - Spyder, PyCharm, VS Code, IDLE, Jupyter - is not a
#  terminal, but input() works in all of them, so an isatty() test
#  would refuse to ask the very people most likely to be running this
#  from an IDE.  If a read genuinely fails, the INPUTS block is used
#  unchanged and the run never hangs waiting for input that cannot
#  arrive.
# =====================================================================

# (ASK_FOR_INPUTS is set at the top of this file, with the other
#  switches, because that is where anyone would look for it.)


# ------------------------------------------------------------ the spec
#  (key, label, kind, lo, hi, unit, choices)
#  kind: "f" float | "i" int | "b" yes/no | "c" choice | "s" free text
_GROUPS = [
    ("Project", [
        ("project_name", "Project name",                  "s", None, None, "",       None),
        ("analyst",      "Analyst",                       "s", None, None, "",       None),
        ("notes",        "Notes (printed in the report "
                         "header)",                       "s", None, None, "",       None),
    ]),
    ("Site and geometry", [
        ("gamma",      "Unit weight of the rock",         "f",  5.0,   40.0, "kN/m3", None),
        ("H_cut",      "Height of the cut",               "f",  0.1, 1000.0, "m",     None),
        ("psi_f",      "Dip of the cut face",             "f",  1.0,   90.0, "deg",   None),
        ("alpha_f",    "Dip direction of the cut face",   "f",  0.0,  360.0, "deg",   None),
        ("beta",       "Natural hillside angle",          "f",  0.0,   89.0, "deg",   None),
        ("z_ref",      "Reference depth at which the ambient "
                       "regional tensor is evaluated: 0 derives "
                       "it from the cut height, or give a depth "
                       "to override",                     "f",  0.0, 5000.0, "m",     None),
    ]),
    ("Rock mass", [
        ("GSI",        "Geological Strength Index",       "f",  5.0,  100.0, "",      None),
        ("D",          "Near-face disturbance factor, for the "
                       "blast-damaged skin of the cut. Does NOT "
                       "enter the ambient regional tensor",
                                                          "f",  0.0,    1.0, "",      None),
        ("D_regional", "Optional regional-mass disturbance scenario at the "
                       "reference depth. Normally 0; above zero only "
                       "for a mass disturbed at depth. This is the "
                       "one that moves the stress ratio",
                                                          "f",  0.0,    1.0, "",      None),
        ("nu",         "Poisson's ratio",                 "f", 0.05,   0.49, "",      None),
        ("E_override", "Measured rock-mass modulus "
                       "(0 = use Hoek & Diederichs)",     "f",  0.0,  200.0, "GPa",   None),
    ]),
    ("Regional stress", [
        ("regime",     "Faulting regime",                 "c", None, None, "",
                                             ["NF", "SS", "RF"]),
        ("R",          "Stress ratio R",                  "f",  0.0,    1.0, "",      None),
        ("alpha_H",    "Azimuth of S_Hmax from north",    "f",  0.0,  360.0, "deg",   None),
        ("mu",         "Crustal friction coefficient",    "f",  0.1,    1.5, "",      None),
        ("k_cap",      "Cap on k",                        "f",  0.1,   10.0, "",      None),
        ("k_override", "Measured k (0 = use Sheorey; "
                       "set this for cratonic or "
                       "extensional sites)",              "f",  0.0,   10.0, "",      None),
        ("u",          "Pore pressure on the joints",     "f",  0.0,   20.0, "MPa",   None),
    ]),
    ("Joint surface", [
        ("phi_b",      "Basic friction angle (tilt "
                       "test)",                           "f",  5.0,   60.0, "deg",   None),
        ("r_wet",      "Schmidt rebound, wet joint "
                       "wall",                            "f",  5.0,   80.0, "",      None),
        ("R_dry",      "Schmidt rebound, dry sawn "
                       "rock",                            "f",  5.0,   80.0, "",      None),
        ("JRC0",       "Laboratory JRC",                  "f",  0.0,   20.0, "",      None),
        ("L_n",        "In-situ block length",            "f", 0.01, 1000.0, "m",     None),
        ("L_0",        "Laboratory reference length",     "f", 0.01,   10.0, "m",     None),
        ("phi_cap",    "Cap on the mobilised friction "
                       "angle",                           "f", 30.0,   89.0, "deg",   None),
    ]),
    ("Kinematics and sampling", [
        ("lateral",     "Lateral limit for planar "
                        "sliding",                        "f",  1.0,   90.0, "deg",   None),
        ("soft",        "Softening width of the graded "
                        "test",                           "f",  0.0,   45.0, "deg",   None),
        ("scan_trend",  "Scanline trend",                 "f",  0.0,  360.0, "deg",   None),
        ("scan_plunge", "Scanline plunge",                "f",-90.0,   90.0, "deg",   None),
    ]),
    ("What to compute", [
        ("grid_step",   "Orientation sweep step",         "f",  0.5,   10.0, "deg",   None),
        ("do_mc",       "Monte Carlo uncertainty "
                        "propagation",                    "b", None, None, "",      None),
        ("mc_samples",  "Monte Carlo samples",            "i",  100, 1000000, "",     None),
        ("mc_seed",     "Random seed (fixed = "
                        "reproducible)",                  "i",    0, 2**31-1, "",     None),
        ("do_sens",     "One-at-a-time sensitivity",      "b", None, None, "",      None),
    ]),
    ("Output", [
        ("_show_plots", "Draw the figures on screen",     "b", None, None, "",      None),
        ("_greyscale",  "Black-and-white figures",        "b", None, None, "",      None),
        ("_dpi",        "Figure resolution",              "i",   60,    600, "dpi",   None),
        ("_save",       "Output folder",                  "s", None, None, "",      None),
    ]),
]


def _console_available():
    """Is there anything we could read a line from?

    This deliberately does NOT test isatty().  The console in Spyder,
    PyCharm, VS Code, IDLE and Jupyter is not a terminal, but input()
    works in all of them, so an isatty() test refuses to ask exactly
    the people most likely to be running this from an IDE.  The only
    thing that really matters is whether a read succeeds, and the way
    to find that out is to try one: _readline() turns a failed read
    into _NoConsole, and the caller falls back to the INPUTS block.

    So all this does is rule out the case where there is no stdin
    object at all - a pythonw.exe or packaged GUI launch - where even
    attempting input() would raise.
    """
    try:
        import sys as _s
        st = getattr(_s, "stdin", None)
        if st is None:
            return False
        if getattr(st, "closed", False):
            return False
        return True
    except Exception:
        return False


class _NoConsole(Exception):
    pass


def _readline(prompt):
    try:
        return input(prompt)
    except (EOFError, OSError):
        raise _NoConsole()


def _fmt(v):
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        s = f"{v:.6g}"
        return s
    if v is None or v == "":
        return "(blank)"
    return str(v)


def _ask_one(key, label, kind, lo, hi, unit, choices, default):
    """Ask for one value until it is acceptable.  Enter keeps the default."""
    tail = f" [{_fmt(default)}]"
    if unit:
        tail = f" ({unit})" + tail
    if kind == "c":
        tail = f" {'/'.join(choices)}" + f" [{_fmt(default)}]"
    if kind == "b":
        tail = f" yes/no [{_fmt(default)}]"
    if kind in ("f", "i") and lo is not None and hi is not None:
        tail = (f" ({unit}, {_fmt(lo)} to {_fmt(hi)})" if unit
                else f" ({_fmt(lo)} to {_fmt(hi)})") + f" [{_fmt(default)}]"

    if kind == "s":
        tail += ' (- to clear)' if default else ""

    while True:
        raw = _readline(f"    {label}{tail}: ").strip()
        if raw == "":
            return default
        if raw in ("?", "help"):
            print("      Press Enter to keep the bracketed value.")
            if kind == "s":
                print("      Type a single - to clear it instead.")
            continue
        if kind == "s":
            # Enter keeps the current value, so there has to be some way of
            # saying "empty".  A lone hyphen, or the word none, does it.
            return "" if raw in ("-", "none", "None") else raw
        if kind == "b":
            low = raw.lower()
            if low in ("y", "yes", "t", "true", "1", "on"):
                return True
            if low in ("n", "no", "f", "false", "0", "off"):
                return False
            print("      Please answer yes or no.")
            continue
        if kind == "c":
            for c in choices:
                if raw.lower() == c.lower():
                    return c
            print(f"      Please choose one of: {', '.join(choices)}.")
            continue
        try:
            val = float(raw) if kind == "f" else int(round(float(raw)))
        except ValueError:
            print("      That is not a number.")
            continue
        if lo is not None and val < lo:
            print(f"      Too small - the lowest sensible value is {_fmt(lo)}.")
            continue
        if hi is not None and val > hi:
            print(f"      Too large - the highest sensible value is {_fmt(hi)}.")
            continue
        return val


def _ask_sets(current):
    """Collect the discontinuity sets.  Blank name ends the list."""
    print("\n  Discontinuity sets")
    if current:
        print("    current:")
        for i, s in enumerate(current, 1):
            print(f"      {i}. {s['name']:<16} {s['dip']:.0f}/{s['dip_dir']:.0f}")
    ans = _readline("    Replace the sets? yes/no [no]: ").strip().lower()
    if ans not in ("y", "yes", "t", "true", "1"):
        return list(current)

    print("    Enter each set as name, dip, dip direction.")
    print("    Dip direction is a bearing 0-360; write 65, not 065.")
    print("    Press Enter on the name to finish.")
    out = []
    while True:
        n = len(out) + 1
        name = _readline(f"      set {n} name (Enter to finish): ").strip()
        if name == "":
            if out:
                return out
            print("      At least one set is needed.")
            continue
        dip = _ask_one("dip", f"set {n} dip", "f", 0.0, 90.0, "deg",
                       None, 45.0)
        ddir = _ask_one("dip_dir", f"set {n} dip direction", "f", 0.0, 360.0,
                        "deg", None, 0.0)
        jrc = _readline("      Set JRC (Enter for common JRC): ").strip()
        row = {"name": name, "dip": float(dip), "dip_dir": float(ddir)}
        if jrc:
            row["JRC0"] = float(jrc)
            if not 0 <= row["JRC0"] <= 20: raise InputError("Set JRC must be 0–20")
        out.append(row)
        if len(out) >= 12:
            print("      Twelve sets is the practical limit; stopping here.")
            return out


def _cross_checks(p):
    """Warn about combinations that are legal singly but wrong together."""
    msgs = []
    if p["beta"] >= p["psi_f"]:
        msgs.append(
            f"The hillside angle ({p['beta']:.0f} deg) is not less than the "
            f"face dip ({p['psi_f']:.0f} deg). A cut flatter than the hill "
            "it is made in is not a cut. The ambient field does not depend "
            "on either angle, so the stress results are unaffected, but the "
            "geometry as entered does not describe an excavation and the "
            "kinematic screen should be read with that in mind.")
    if p["R_dry"] < p["r_wet"]:
        msgs.append(
            f"The dry sawn rebound ({p['R_dry']:.0f}) is below the wet joint "
            f"wall rebound ({p['r_wet']:.0f}). Normally the fresh dry surface "
            "is the harder of the two; check the two readings have not been "
            "swapped.")
    if p["regime"] == "NF" and p["k_override"] == 0.0:
        msgs.append(
            "Normal faulting with k from Sheorey's relation: Sheorey is "
            "regime-blind and returns k > 1 at shallow depth, which is a "
            "thrust-like state. For a genuinely extensional site enter a "
            "measured k instead.")
    if p["L_n"] <= p["L_0"]:
        msgs.append(
            f"The in-situ block length ({p['L_n']:.3g} m) is not greater than "
            f"the laboratory length ({p['L_0']:.3g} m), so the Barton-Bandis "
            "scale correction will not reduce the roughness. That is only "
            "right if the block really is laboratory-sized.")
    return msgs


def _echo(p, show_plots, grey, dpi, save):
    print("\n" + "-" * 70)
    print("  The run will use:")
    print("-" * 70)
    for title, items in _GROUPS:
        if title == "Output":
            continue
        print(f"  {title}")
        for key, label, kind, lo, hi, unit, choices in items:
            u = f" {unit}" if unit else ""
            print(f"    {label[:46]:<46} {_fmt(p[key])}{u}")
    print("  Discontinuity sets")
    for i, s in enumerate(p["sets"], 1):
        print(f"    {i}. {s['name']:<20} {s['dip']:.0f}/{s['dip_dir']:.0f}")
    print("  Output")
    print(f"    {'figures on screen':<46} {_fmt(show_plots)}")
    print(f"    {'black and white':<46} {_fmt(grey)}")
    print(f"    {'figure resolution':<46} {dpi} dpi")
    print(f"    {'output folder':<46} {save or '(none)'}")
    print("-" * 70)


def _as_block(p, show_plots, grey, dpi, save):
    """The answers, as a Python INPUTS block to paste back into this file."""
    L = ["INPUTS = dict("]
    for title, items in _GROUPS:
        if title == "Output":
            continue
        L.append(f"    # --- {title.lower()}")
        for key, label, kind, lo, hi, unit, choices in items:
            v = p[key]
            v = f'"{v}"' if isinstance(v, str) else _fmt(v) if not isinstance(
                v, bool) else ("True" if v else "False")
            L.append(f"    {key:<12} = {v},")
    L.append(f"    toppling_geometry = {p.get('toppling_geometry', {})!r},")
    L.append("    sets = [")
    for s in p["sets"]:
        L.append(f"        {s!r},")
    L.append("    ],")
    L.append(")")
    L.append(f"SHOW_PLOTS  = {'True' if show_plots else 'False'}")
    L.append(f"SAVE_FOLDER = " + (f'"{save}"' if save else "None"))
    L.append(f"GREYSCALE   = {'True' if grey else 'False'}")
    L.append(f"PLOT_DPI    = {dpi}")
    return "\n".join(L)


def collect_inputs():
    """Ask for the inputs.  Returns (params, show_plots, grey, dpi, save).

    Falls back silently to the INPUTS block if there is no console.
    """
    p = dict(DEFAULTS)
    p.update(INPUTS)
    show_plots, grey, dpi, save = SHOW_PLOTS, GREYSCALE, PLOT_DPI, SAVE_FOLDER

    if not ASK_FOR_INPUTS:
        return p, show_plots, grey, dpi, save

    def _no_console():
        print("  Nothing can be read from this program's input, so the "
              "INPUTS block in the file is being used as it stands.")
        print("  (That happens when the output is piped to a file or there "
              "is no console at all. Any IDE console - Spyder, PyCharm, VS "
              "Code, IDLE, Jupyter - can be typed into and will be asked.)")

    if not _console_available():
        _no_console()
        return p, show_plots, grey, dpi, save

    staging = dict(p)
    staging["_show_plots"] = show_plots
    staging["_greyscale"] = grey
    staging["_dpi"] = dpi
    staging["_save"] = save or ""

    print()
    print("  Press Enter at any prompt to keep the value in brackets,")
    print("  so pressing Enter the whole way through runs the example")
    print("  already in the file.")
    print()

    # The very first read is also the test of whether reading works at
    # all.  If it fails there is no console, and the INPUTS block stands.
    try:
        quick = _readline("  Skip the questions and run with the values "
                          "already in the file? yes/no [no]: ").strip().lower()
    except _NoConsole:
        _no_console()
        return p, show_plots, grey, dpi, save
    except KeyboardInterrupt:
        print("\n  Interrupted. Using the INPUTS block from the file.")
        return p, show_plots, grey, dpi, save

    if quick in ("y", "yes", "t", "true", "1"):
        return p, show_plots, grey, dpi, save

    try:
        for title, items in _GROUPS:
            ans = _readline(f"\n  {title} - go through these? "
                            f"yes/no [yes]: ").strip().lower()
            if ans in ("n", "no", "f", "false", "0"):
                continue
            for key, label, kind, lo, hi, unit, choices in items:
                staging[key] = _ask_one(key, label, kind, lo, hi, unit,
                                        choices, staging[key])

        staging["sets"] = _ask_sets(staging["sets"])
        print("\n  Optional toppling mechanics: leave blank for screening only.")
        print("  Enter a JSON object keyed by exact joint set name (see toppling_results docstring).")
        print("  Type {} to clear existing geometry; Enter retains current geometry.")
        while True:
            raw = _readline("  Toppling geometry JSON: ").strip()
            if not raw:
                break
            try:
                g = json.loads(raw)
                if not isinstance(g, dict): raise ValueError('expected JSON object')
                staging['toppling_geometry'] = g
                break
            except ValueError as exc:
                print(f"  Invalid JSON: {exc}")

    except _NoConsole:
        print("\n  Input stream closed; using the values collected so far.")
    except KeyboardInterrupt:
        print("\n  Interrupted. Using the INPUTS block from the file.")
        return p, show_plots, grey, dpi, save

    show_plots = bool(staging.pop("_show_plots"))
    grey = bool(staging.pop("_greyscale"))
    dpi = int(staging.pop("_dpi"))
    save = staging.pop("_save") or None
    p = staging

    for m in _cross_checks(p):
        print("\n  NOTE: " + m)

    _echo(p, show_plots, grey, dpi, save)

    try:
        go = _readline("  Run with these? yes/no, or 'r' to start the "
                       "questions again [yes]: ").strip().lower()
        if go in ("r", "redo", "again"):
            return collect_inputs()
        if go in ("n", "no", "f", "false", "0"):
            print("  Stopped. Nothing has been computed.")
            raise SystemExit(0)
        keep = _readline("  Save these answers as an INPUTS block you can "
                         "paste into the file? yes/no [no]: ").strip().lower()
        if keep in ("y", "yes", "t", "true", "1"):
            fn = "sika_inputs_used.py"
            with open(fn, "w", encoding="utf-8") as fh:
                fh.write("# Generated by SIKA. Paste over the INPUTS block "
                         "in sika_single_file.py.\n")
                fh.write(_as_block(p, show_plots, grey, dpi, save) + "\n")
            print(f"  Written to {os.path.abspath(fn)}")
    except _NoConsole:
        pass
    except KeyboardInterrupt:
        print("\n  Interrupted before the run started.")
        raise SystemExit(0)

    return p, show_plots, grey, dpi, save


# =====================================================================
#  The run
# =====================================================================

BATSERI_INPUTS = {'BT01': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 60,
          'H_cut': 43.6,
          'JRC0': 5.0,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 160,
          'analyst': '',
          'beta': 45,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT01',
          'psi_f': 60,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 160,
          'sets': [{'JRC': 5,
                    'dip': 65.0,
                    'dip_dir': 310.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 5,
                    'dip': 75.0,
                    'dip_dir': 200.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 5,
                    'dip': 60.0,
                    'dip_dir': 20.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 1.0}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT02': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 70,
          'H_cut': 13,
          'JRC0': 7.833333333333333,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 165,
          'analyst': '',
          'beta': 43,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT02',
          'psi_f': 85,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 165,
          'sets': [{'JRC': 11,
                    'dip': 46.0,
                    'dip_dir': 330.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 0.9999999999999999},
                   {'JRC': 7.5,
                    'dip': 75.0,
                    'dip_dir': 210.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 5,
                    'dip': 60.0,
                    'dip_dir': 105.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 1.0}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT03': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 80,
          'H_cut': 15.8,
          'JRC0': 11.833333333333334,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 190,
          'analyst': '',
          'beta': 55,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT03',
          'psi_f': 70,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 190,
          'sets': [{'JRC': 11,
                    'dip': 25.0,
                    'dip_dir': 80.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 0.9999999999999999},
                   {'JRC': 7.5,
                    'dip': 55.0,
                    'dip_dir': 325.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 17,
                    'dip': 50.0,
                    'dip_dir': 165.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 1.0}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT04': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 70,
          'H_cut': 24.7,
          'JRC0': 8.5,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 200,
          'analyst': '',
          'beta': 60,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT04',
          'psi_f': 80,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 200,
          'sets': [{'JRC': 11,
                    'dip': 50.0,
                    'dip_dir': 200.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 9.5,
                    'dip': 55.0,
                    'dip_dir': 150.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 5,
                    'dip': 80.0,
                    'dip_dir': 150.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 1.0}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT05': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 80,
          'H_cut': 34,
          'JRC0': 8.666666666666666,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 210,
          'analyst': '',
          'beta': 60,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT05',
          'psi_f': 75,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 210,
          'sets': [{'JRC': 7.5,
                    'dip': 60.0,
                    'dip_dir': 205.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 11,
                    'dip': 35.0,
                    'dip_dir': 40.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 0.9999999999999999},
                   {'JRC': 7.5,
                    'dip': 70.0,
                    'dip_dir': 120.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 0.9999999999999999}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT06': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 80,
          'H_cut': 24,
          'JRC0': 2.3333333333333335,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 200,
          'analyst': '',
          'beta': 45,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT06',
          'psi_f': 75,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 200,
          'sets': [{'JRC': 3,
                    'dip': 70.0,
                    'dip_dir': 130.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 0.9999999999999999},
                   {'JRC': 3,
                    'dip': 33.0,
                    'dip_dir': 50.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 1,
                    'dip': 90.0,
                    'dip_dir': 130.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 1.0}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT07': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 60,
          'H_cut': 73.87,
          'JRC0': 5.0,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 190,
          'analyst': '',
          'beta': 40,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT07',
          'psi_f': 70,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 190,
          'sets': [{'JRC': 1,
                    'dip': 25.0,
                    'dip_dir': 20.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 11,
                    'dip': 65.0,
                    'dip_dir': 200.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 1.0},
                   {'JRC': 3,
                    'dip': 70.0,
                    'dip_dir': 140.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 0.9999999999999999}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0},
 'BT08': {'D': 1,
          'D_regional': 0,
          'E_override': 0.0,
          'GSI': 50,
          'H_cut': 14.87,
          'JRC0': 7.333333333333333,
          'L_0': 0.1,
          'L_n': 0.5,
          'R': 0.5,
          'R_dry': 45,
          'alpha_H': 154,
          'alpha_f': 200,
          'analyst': '',
          'beta': 46,
          'depth_multiple': 2,
          'do_mc': True,
          'do_sens': True,
          'field_length': 0.5,
          'field_mu': 0.8,
          'gamma': 26.7,
          'grid_step': 2.0,
          'k_cap': 3.5,
          'k_override': 0,
          'lateral': 20.0,
          'mc_samples': 10000,
          'mc_seed': 20261118,
          'mi': 10.0,
          'mu': 0.85,
          'notes': 'Dry normal-faulting scenario for Batseri',
          'nu': 0.31,
          'phi_b': 32.8,
          'phi_cap': 70.0,
          'project_name': 'BT08',
          'psi_f': 75,
          'r_wet': 45,
          'regime': 'NF',
          'scan_plunge': 0.0,
          'scan_trend': 200,
          'sets': [{'JRC': 9.5,
                    'dip': 50.0,
                    'dip_dir': 250.0,
                    'name': 'J1',
                    'readings': 1,
                    'resultant': 0.9999999999999999},
                   {'JRC': 5,
                    'dip': 50.0,
                    'dip_dir': 40.0,
                    'name': 'J2',
                    'readings': 1,
                    'resultant': 0.9999999999999999},
                   {'JRC': 7.5,
                    'dip': 56.0,
                    'dip_dir': 60.0,
                    'name': 'J3',
                    'readings': 1,
                    'resultant': 1.0}],
          'sigma_ci': 0.0,
          'soft': 5.0,
          'toppling_geometry': {},
          'u': 0.0,
          'z_ref': 0}}

# Batseri extension. The original Sheorey calculations remain the comparator.
def nf_environment(p, eta, azimuth=None, R=None, mu=None):
    """Dry Andersonian NF principal stresses and ENU tensor, in MPa.
    eta is a specified fraction of limiting differential stress, not probability.
    Supports scalars and 1-D arrays. No measured k or groundwater is inferred.
    """
    if p['regime'] != 'NF' or p['u'] != 0 or p.get('k_override',0) != 0:
        raise InputError("NF scenarios require dry NF inputs and no k override.")
    if p['k_cap'] < 1:
        raise InputError("Full envelope requires k_cap >= 1.")
    r=p['R'] if R is None else float(R)
    m=p['mu'] if mu is None else float(mu)
    a=float(p['alpha_H'] if azimuth is None else azimuth)%180
    e=np.asarray(eta,float)
    v=resolve_anchor(p)['z_ref']*p['gamma']/1000
    if (e.ndim>1 or e.size==0 or not np.all(np.isfinite(e)) or
        np.any((e<0)|(e>1)) or not 0<=r<=1 or m<=0 or v<=0 or
        not np.isfinite([a,m,v,p['k_cap']]).all()):
        raise InputError("Check eta and R in [0,1], azimuth, depth and friction.")
    delta=e*v*(1-1/frictional_limit(m))
    h=v-delta
    H=v-(1-r)*delta
    k=(H+h)/(2*v)
    d=np.array([np.sin(np.radians(a)),np.cos(np.radians(a)),0.])
    tensor=(h[...,None,None]*np.eye(3)+(H-h)[...,None,None]*np.outer(d,d))
    tensor[...,2,2]=v
    return dict(Sv=v,SH=H,Sh=h,k=k,sigma=tensor,eta=e,alpha_H=a,R=r,mu=m)


def nf_diagnostics(p, eta, azimuth=None, R=None, mu=None):
    """Same plane-strength law as analyse_set, evaluated over a dry NF family."""
    env=nf_environment(p,eta,azimuth,R,mu)
    results={}
    for j in p['sets']:
        n=normal_vector(j['dip'],j['dip_dir'])
        t=env['sigma']@n
        sn=t@n
        tau=np.linalg.norm(t-sn[...,None]*n,axis=-1)
        tau=np.where(env['eta']==0,0.,tau)
        fp=friction_params(dict(p,JRC0=j.get('JRC',j.get('JRC0',p['JRC0']))))
        M,phi,valid=M_ratio(tau,sn,fp['JRC_n'],fp['JCS_n'],fp['phi_r'],p['phi_cap'])
        if j['name'] in results:
            raise InputError('Unique joint names required.')
        results[j['name']]=dict(M=M,valid=valid & np.isfinite(M),sn=sn,tau=tau,phi=phi)
    return env,results


def batseri_batch(folder='batseri_scenarios'):
    """Repeat the published dry cases. Keep individual wedge planes separate."""
    import matplotlib.pyplot as plt
    os.makedirs(folder,exist_ok=True)
    data=BATSERI_INPUTS
    summary=[];planes=[];pairs=[];stresses=[];comparison=[]
    eta=np.linspace(0,1,2001)
    fig,axes=plt.subplots(1,2,figsize=(10,3.8),sharey=True)
    for cut,p in data.items():
        validate(p)
        wedges=[w for w in wedge_screen(p['sets'],p['psi_f'],p['alpha_f'],p['phi_b']) if w['slides']]
        for m in (.70,.85):
            ref=stress_chain(resolve_anchor(dict(p,mu=m)))
            comparison.append(dict(cut=cut,mu=m,k_raw=ref['k_raw'],k_used=ref['k'],Sv=ref['Sv'],SH=ref['SH'],Sh=ref['Sh']))
            for panel,az in enumerate((154,15)):
                for ri in range(11):
                    r=ri/10
                    env,rows=nf_diagnostics(p,eta,az,r,m)
                    base=dict(cut=cut,mu=m,azimuth=az,R=r)
                    for name,row in rows.items():
                        v=row['valid'];M=row['M']
                        i=int(np.argmax(np.where(v,M,-np.inf))) if v.any() else None
                        summary.append(dict(base,joint=name,valid_steps=int(v.sum()),
                            max_numerical=float(np.max(M)),max_valid=M[i] if i is not None else None,
                            eta_at_valid_max=eta[i] if i is not None else None,
                            k_at_valid_max=env['k'][i] if i is not None else None,
                            valid_ge_1=int(np.sum(v & (M>=1)))))
                    if ri!=5: continue
                    for i in range(0,len(eta),500):
                        z=dict(base,eta=eta[i],k=env['k'][i])
                        t=env['sigma'][i]
                        stresses.append(dict(z,Sv=env['Sv'],SH=env['SH'][i],Sh=env['Sh'][i],
                                             EE=t[0,0],NN=t[1,1],EN=t[0,1]))
                        for name,row in rows.items():
                            planes.append(dict(z,joint=name,**{key:v[i] for key,v in row.items()}))
                        for w in wedges:
                            a,b=w['pair'].split(' x ')
                            pairs.append(dict(z,pair=w['pair'],M_A=rows[a]['M'][i],valid_A=rows[a]['valid'][i],
                                              M_B=rows[b]['M'][i],valid_B=rows[b]['valid'][i]))
                    if m==.85:
                        for name,col in [('BT04 J1','#176389'),('BT05 J1','#b9471a'),('BT07 J2','#00816e')]:
                            site,joint=name.split()
                            if cut==site:
                                q=rows[joint]
                                axes[panel].plot(eta,np.where(q['valid'],q['M'],np.nan),label=name,c=col,lw=2)
    for ax,az in zip(axes,('154°','015°')):
        ax.set(xlim=(0,1),ylim=(0,.7),xlabel='Differential stress fraction η',title='Maximum horizontal stress azimuth '+az)
        ax.grid(alpha=.22);ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Ambient mobilisation M')
    axes[1].legend(frameon=False,loc='upper left')
    fig.tight_layout();fig.savefig(os.path.join(folder,'batseri_eta.png'),dpi=400);plt.close(fig)
    for name,records in [('reference',comparison),('stresses',stresses),('sets',planes),
                         ('wedge_planes',pairs),('envelope',summary)]:
        with open(os.path.join(folder,name+'.csv'),'w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=records[0].keys());w.writeheader();w.writerows(records)
    print('Batseri dry NF scenarios saved in',os.path.abspath(folder))
    print('Use max_valid with valid_steps. No measured stress or wedge equilibrium is inferred.')


def nf_tests():
    p=BATSERI_INPUTS['BT05']
    for r in (0.,.5,1.):
        for az in (154,15):
            for m in (.70,.85):
                env,sets=nf_diagnostics(p,[0,.5,1],az,r,m)
                np.testing.assert_allclose(env['k'][::-1],np.linspace(*admissible_k(r,'NF',m),3),atol=1e-12,rtol=0)
                np.testing.assert_allclose(env['Sv']/env['Sh'][-1],frictional_limit(m),atol=1e-12,rtol=0)
                for i,k in enumerate(env['k']):
                    t,_=build_ambient_tensor(env['Sv'],k,r,az,'NF',m)
                    np.testing.assert_allclose(t,env['sigma'][i],atol=1e-12,rtol=0)
                np.testing.assert_equal(sets['J1']['M'][0],0.)
    print('  PASS T19 dry NF envelope, stress ordering, headings and isotropic endpoint')


def run():
    import matplotlib.pyplot as plt

    print("=" * 70)
    print(f"  SIKA {VERSION} - Stress-Integrated Kinematic Analysis")
    print("=" * 70)

    p, show_plots, grey, dpi, save_folder = collect_inputs()

    PL.MODE = "grey" if grey else "journal"

    print()
    print("=" * 70)
    print(f"  SIKA {VERSION}   {p.get('project_name', '')}")
    print("=" * 70)

    res = analyse(p, progress=lambda m: print("  " + m))

    print()
    print(text_report(res))

    if res["warnings"]:
        print("\nWARNINGS")
        for w in res["warnings"]:
            print("  - " + w)

    if save_folder:
        os.makedirs(save_folder, exist_ok=True)
        with open(os.path.join(save_folder, "report.txt"), "w",
                  encoding="utf-8") as fh:
            fh.write(text_report(res))
        write_csv(res, save_folder, "run")

    figs = []
    jobs = [(name, fn, res) for name, fn in PLOTS if fn not in (plot_mc, plot_tornado)]
    jobs += [(f"Monte Carlo set {i+1}", plot_mc, dict(res, mc=m)) for i,m in enumerate(res.get("mc_all", []))]
    jobs += [(f"Sensitivity set {i+1}", plot_tornado, dict(res, sens=t)) for i,t in enumerate(res.get("sens_all", []))]
    for name, fn, plot_res in jobs:
        fig = plt.figure(figsize=(9, 6.2), dpi=dpi)
        fn(fig, plot_res)
        figs.append(fig)
        if save_folder:
            slug = name.lower().replace(" ", "_").replace("\u2014", "-")
            fig.savefig(os.path.join(save_folder, slug + ".png"),
                        dpi=max(dpi, 200), bbox_inches="tight",
                        facecolor="white")

    if save_folder:
        n = len(os.listdir(save_folder))
        print(f"\n{n} files written to {os.path.abspath(save_folder)}")

    if show_plots:
        plt.show()
    else:
        for f in figs:
            plt.close(f)
    return res


if __name__ == "__main__":
    # The kernel self tests run first, so a broken install or a bad edit to
    # the stress kernel is caught before any result is printed. By this point
    # every function they touch is defined.
    if not self_test(verbose=True):
        raise SystemExit("SIKA self tests failed; not running the analysis.")
    if not toppling_self_test():
        raise SystemExit("Toppling tests failed.")
    print("Optional toppling analytical tests passed.")
    import sys
    nf_tests()
    if "--batseri" in sys.argv[1:]:
        batseri_batch()
    else:
        result = run()
