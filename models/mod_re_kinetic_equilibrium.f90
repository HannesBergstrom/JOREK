!> Kinetic runaway-electron (RE) drift-surface equilibrium.
!>
!> Given a discrete set of RE momentum/pitch classes s = 1..n (read from a
!> plain-text table) and a target safety-factor profile q_t(psihat_n), the
!> Grad-Shafranov source is built such that the RE current density lies on
!> drift surfaces, i.e. surfaces of constant canonical toroidal momentum
!>
!>     A_s(R,Z) = gamma_s m_e v_par,s R - e psi        (small-pitch form)
!>
!> instead of flux surfaces. The stationary guiding-centre density of each
!> class is n_s = w_s Nprof(Ahat_s)/R with ONE common normalized profile
!> function Nprof shared by all classes, where Ahat_s is the per-class
!> normalized invariant label (0 at the class drift axis, 1 at the outboard
!> midplane edge). The resulting toroidal current density
!> j_phi = -e sum_s v_par,s n_s enters the GS equation as
!>
!>     Delta* psi = mu0 e sum_s v_par,s w_s Nprof(Ahat_s(psi;R,Z))
!>
!> (the 1/R of n_s cancels the R of the GS right-hand side). Nprof is
!> determined by an outer profile-transplant iteration matching the target
!> q profile. Physics basis: V. Bandaru and M. Hoelzl, Phys. Plasmas 30,
!> 092508 (2023), Formulation B, Eqs. (3.23)-(3.27) and Sec. IV, generalized
!> from mono-energetic to multiple classes. The motivation is that at high RE
!> energy the drift-orbit shift is comparable to profile scale lengths near
!> the axis, so markers initialized on flux surfaces do not relax to the
!> intended q profile; the only quantity conserved per marker during an
!> axisymmetric relaxation is A_s, so the equilibrium is constructed in
!> invariant space from the start.
!>
!> A standalone reference implementation with the validation of the physics
!> and of the iteration scheme lives in util/re_equilibrium_prototype/
!> (see its README for the numerically-motivated choices: cumulative
!> transplant, ratio clamp, q-space convergence metric).
!>
!> All new functionality is inactive unless re_kinetic_equilibrium = .true.
!> Everything here works in the same units as the JOREK equilibrium solver
!> (psi, R, Z as in the restart files; mu0 explicit in the source), with the
!> class quantities (v_par, Nprof) kept in SI.
module mod_re_kinetic_equilibrium

use constants, only: MU_ZERO, EL_CHG, MASS_ELECTRON, SPEED_OF_LIGHT, PI

implicit none

private

! --- namelist parameters
public :: re_kinetic_equilibrium, re_eq_dist_file, re_eq_dist_format,          &
          re_eq_q_file, re_eq_match_mode, re_eq_map_mode,                      &
          re_eq_nprof_file,                                                    &
          re_eq_I_RE,                                                          &
          re_eq_xi_min, re_eq_alpha_out, re_eq_tol_q, re_eq_tol_q_soft,        &
          re_eq_edge_taper, re_eq_l_beam, re_eq_l_beam_width,                  &
          re_eq_ratio_clamp, re_eq_absorbing_edge, re_eq_op_lambda,             &
          re_eq_smooth_len,                                                    &
          re_eq_lcfs_a, re_eq_lcfs_kappa,                                      &
          re_eq_max_it_out, re_eq_n_l, re_eq_n_q_levels,                       &
          re_eq_finite_pitch,                                                  &
          re_eq_n_alpha, re_eq_av_zeff, re_eq_av_ztot,                         &
          re_eq_av_e_over_ec, re_eq_av_lnlambda
! --- driver interface (used by equilibrium.f90 and the GS element assembly)
public :: re_eq_init, re_eq_update_labels, re_eq_rescale_current,              &
          re_eq_shift_labels,                                                  &
          re_eq_source, re_eq_source_derivs, re_eq_outer_update,               &
          re_eq_write_output, re_eq_finalize, re_eq_done,                      &
          re_eq_ph_beam_max, re_eq_restart_outer, re_eq_lcfs_update,        &
          re_eq_finishing, re_eq_size_active
! --- exposed for the standalone unit test (util/re_equilibrium_prototype)
public :: re_cl_alpha, re_cl_A_edge
public :: re_eq_spectrum_classes, re_eq_gauss_legendre

! ------------------------------------------------------------------
! --- Namelist input parameters (registered in the model's in1 group)
! ------------------------------------------------------------------
logical            :: re_kinetic_equilibrium = .false. !< master switch: RE drift-surface equilibrium
character(len=256) :: re_eq_dist_file   = 'none'      !< RE momentum distribution table
character(len=32)  :: re_eq_dist_format = 'ekin_xi_w' !< table format (see re_eq_read_distribution)
character(len=256) :: re_eq_q_file      = 'none'      !< target q profile table: psihat_n, q_t
character(len=256) :: re_eq_nprof_file  = 'none'      !< optional INITIAL GUESS of the RE profile: two
                                                      !< columns Psi_N, n_RE (flux-surface average, in
                                                      !< JOREK units, e.g. jorek2_postproc 'expressions
                                                      !< Psi_N nre' + 'average' of a fluid RE run; '#'
                                                      !< lines skipped). The JOREK-unit density is
                                                      !< constant on a flux surface (SI = it / R), the
                                                      !< same form as w*Nprof/R, so Nprof(l) ~ n_RE(Psi_N
                                                      !< = l). Only the SHAPE is used; the label is
                                                      !< identified with Psi_N, exact for a negligible
                                                      !< drift shift. 'none' (default): cylindrical
                                                      !< guess from the target q.
character(len=16)  :: re_eq_match_mode  = 'full_q'    !< 'full_q': match q_t incl. amplitude, I_RE is an output;
                                                      !< 'q_shape': match the shape at prescribed re_eq_I_RE
character(len=16)  :: re_eq_map_mode    = 'contour'   !< label map Ahat<->psihat: 'contour' (default;
                                                      !< average psihat_n over the WHOLE drift
                                                      !< surface A_s=const by nodal kernel regression;
                                                      !< faithful in shaped geometry, where two midplane
                                                      !< points poorly represent the surface and floor the
                                                      !< achievable q match)
real*8             :: re_eq_I_RE        = 0.d0        !< prescribed RE current [A]: held exactly in
                                                      !< q_shape mode, and the target of the optional
                                                      !< total-current constraint in full_q mode: when
                                                      !< nonzero it is held EXACTLY at every inner Picard
                                                      !< iteration by re_eq_rescale_current
real*8             :: re_eq_xi_min      = 0.9d0       !< pitch validity threshold (diagnostic only): classes with
                                                      !< |xi| below it are kept, treated as passing, and the share
                                                      !< of RE current they carry is reported with a warning
! --- continuous avalanche distribution (re_eq_dist_format = 'avalanche').
!     Embreus et al., J. Plasma Phys. 84 (2018) 905840519, eq. (2.17):
!       f_RE(p,xi) ~ A(p) exp[-gamma/gamma_0 - A(p)(1+xi)] / (p^2 (1-e^{-2A}))
!       A(p) = gamma (E/E_c + 1)/(Z_tot + 1),   gamma_0 = c_Z lnLambda,
!       c_Z  = sqrt(5 + Z_eff)
!     All four are INDEPENDENT inputs on purpose: they enter through different
!     routes (Z_eff sets the momentum e-folding gamma_0; Z_tot and E/E_c set
!     only the pitch through A), and a run may well want them evaluated at a
!     different point in time than the current simulation state -- which is
!     also why lnLambda is specified here rather than taken from the
!     resistivity's lnA_center. For the same reason nothing here is derived
!     from the instantaneous plasma parameters.
integer            :: re_eq_n_alpha      = 8          !< quadrature nodes in ln(alpha); 8 puts the
                                                      !< quadrature error ~4 orders below re_eq_tol_q
                                                      !< over 2.3 decades of momentum (measured)
real*8             :: re_eq_av_zeff      = 1.d0       !< Z_eff, sets c_Z = sqrt(5 + Z_eff) -> gamma_0
real*8             :: re_eq_av_ztot      = 1.d0       !< Z_tot in A(p) (pitch width only)
real*8             :: re_eq_av_e_over_ec = 10.d0      !< E/E_c in A(p) (pitch width only)
real*8             :: re_eq_psi_shift    = 0.d0       !< accumulated psi offset applied by
                                                      !< re_eq_shift_labels (free boundary); used to
                                                      !< put re_eq_write_output's grid-derived
                                                      !< quantities in the same frame as the labels
real*8             :: re_eq_av_lnlambda  = 15.d0      !< Coulomb logarithm in gamma_0 = c_Z lnLambda
                                                      !< (independent: e.g. the relativistic form of
                                                      !< the Embreus paper, or a value from another time)
real*8             :: re_eq_alpha_out   = 0.15d0       !< under-relaxation of the outer transplant update
real*8             :: re_eq_tol_q       = 5.d-3       !< outer convergence: max|q/q_t - 1|
real*8             :: re_eq_tol_q_soft  = 8.d-3       !< soft tolerance: a stagnated iteration with best error
                                                      !< below this is accepted with a warning (with one common
                                                      !< Nprof and strongly different class drift shifts, exactly
                                                      !< matching q_t can be outside the range of the ansatz)
real*8             :: re_eq_edge_taper  = 0.d0        !< label width of the linear taper that removes the current
                                                      !< of drift surfaces leaving the domain (Ahat > 1): RE
                                                      !< orbits crossing the wall are lost. A hard clamp instead
                                                      !< (keeping Nprof(1) outside) creates an uncontrollable
                                                      !< halo current that destabilizes the outer iteration; a
                                                      !< too-narrow taper (< ~0.1) makes the transplant gain
                                                      !< vanish abruptly at the edge and the iteration treadmills.
real*8             :: re_eq_l_beam      = 1.d0        !< beam-edge label: the RE current occupies drift surfaces
                                                      !< with Ahat < re_eq_l_beam only, leaving a current-free
                                                      !< (vacuum) annulus between the beam edge and the wall.
                                                      !< For < 1, ALL current-carrying drift orbits are closed
                                                      !< (no scrape-off; the edge taper never activates). In the
                                                      !< zero-drift-orbit limit this label equals the normalized
                                                      !< poloidal flux of the beam edge. Default 1 = wall-limited
                                                      !< beam (previous behaviour). q_t is matched only inside
                                                      !< the beam; q in the vacuum annulus is an output.
real*8             :: re_eq_l_beam_width = 0.1d0      !< label width of the smoothstep roll-off of the beam
                                                      !< current inside [l_beam - width, l_beam]
logical            :: re_eq_absorbing_edge = .true.   !< force Nprof(Ahat = 1) = 0, i.e. treat the last
                                                      !< confined drift surface as an ABSORBING boundary
                                                      !< for the RE density. ON by default: with
                                                      !< re_eq_edge_taper = 0 the profile would otherwise be
                                                      !< cut by a STEP of size Nprof(1), which the finite
                                                      !< elements render as an element-scale ripple with a
                                                      !< Gibbs undershoot -- an artificial current gradient
                                                      !< in an equilibrium whose purpose is marker loading.
                                                      !< Note the justification is numerical, not a kinetic
                                                      !< boundary condition: this model has no transport
                                                      !< operator, so nothing physically forces the density
                                                      !< to vanish at the last confined orbit. Intended for
                                                      !< cases whose domain extends past the LCFS, where
                                                      !< Ahat = 1 lies in the open-field-line region and
                                                      !< the constraint therefore costs nothing where q_t
                                                      !< is demanded. On a domain that IS the LCFS (no
                                                      !< vacuum region, e.g. re_kin_equil_600) it deletes
                                                      !< current exactly where q_t needs it and is very
                                                      !< expensive -- do not enable there.
                                                      !< NOTE it makes re_eq_edge_taper INERT: the taper
                                                      !< only acts for lraw > 1, and re_eq_nprof_eval
                                                      !< clips to [0,1], so once Nprof(1) = 0 the source
                                                      !< already vanishes at and beyond Ahat = 1.
real*8             :: re_eq_lcfs_a      = -1.d0       !< target LCFS minor radius [m]. Two roles:
                                                      !< (1) BOTH phases: when set it replaces amin as
                                                      !< the plasma length scale of the solver (initial
                                                      !< Nprof guess, drift-axis fit radius, printed
                                                      !< d_s) -- with an R_Z_psi_bnd_file amin scales
                                                      !< the DOMAIN boundary, not the plasma; see
                                                      !< re_eq_a_scale.
                                                      !< (2) FREE BOUNDARY ONLY, size target: when set
                                                      !< (> 0) the outer loop
                                                      !< trims R_axis_ref until the measured LCFS_a
                                                      !< reaches it, so the beam has the same size
                                                      !< -- and hence the same q profile -- at any
                                                      !< RE energy. R_axis_ref in the namelist then
                                                      !< becomes only the STARTING value.
                                                      !< Take the target from a low-energy (or the
                                                      !< original fluid) equilibrium: at 100 keV the
                                                      !< kinetic model reproduces the fluid RE model
                                                      !< to 0.13%, so its LCFS is the physical
                                                      !< reference. It is a size target rather than
                                                      !< a q-amplitude target because with the LCFS
                                                      !< and I_RE both fixed the q amplitude is an
                                                      !< OUTPUT: measured on the two diagnostic
                                                      !< runs, 100 keV and 10 MeV taken to a common
                                                      !< LCFS agree in q amplitude to 0.22%.
                                                      !< Use with re_eq_match_mode = 'q_shape'.
                                                      !< Negative (default) leaves R_axis_ref and
                                                      !< all existing behaviour untouched.
real*8             :: re_eq_lcfs_kappa  = -1.d0       !< FREE BOUNDARY ONLY: target LCFS elongation.
                                                      !< Optional second channel of the size control.
                                                      !< Matching only the minor radius leaves the
                                                      !< SHAPE free, and it does not stay put: the
                                                      !< vertical field needed to hold a RE beam
                                                      !< radially grows with energy (the beam has no
                                                      !< thermal pressure term, see Ficker et al,
                                                      !< Nucl. Fusion 59 096036), and that field
                                                      !< squeezes the plasma taller. Measured at a
                                                      !< common a = 0.69489: kappa 1.187 at 100 keV
                                                      !< against 1.20741 at 10 MeV, worth 2.0% of q
                                                      !< amplitude via q ~ a^2 (1+kappa^2)/2. Needs
                                                      !< re_eq_coil_amp for its actuator. Negative
                                                      !< (default) controls the minor radius only.
real*8             :: re_eq_op_lambda   = 1.d-2       !< smoothness regularization of the 'operator'
                                                      !< transplant variant (damped least squares on the
                                                      !< relative Nprof correction); unused otherwise
real*8             :: re_eq_smooth_len  = 0.d0        !< smoothing length, in units of the label l, of a
                                                      !< curvature penalty on the Nprof PROFILE inside the
                                                      !< q-matching solve (re_eq_op_lambda only penalises
                                                      !< the per-iteration STEP, so ripple that q cannot
                                                      !< see is never removed by it). The solve minimises
                                                      !<   mean (q/q_t - 1)^2 + len^4 * int (n'')^2 dl,
                                                      !< n = Nprof/max(Nprof): structure of wavelength
                                                      !< below ~ 2 pi len is suppressed even where q
                                                      !< resolves it, longer q-invisible structure too.
                                                      !< Trades q accuracy for smoothness, so the q error
                                                      !< floors above zero: loosen re_eq_tol_q /
                                                      !< re_eq_tol_q_soft to what is acceptable.
                                                      !< Typical 0.01 - 0.03. 0 (default) = off, the
                                                      !< solve is then unchanged.
real*8             :: re_eq_ratio_clamp = 2.d0        !< per-iteration clamp of the transplant ratio
integer            :: re_eq_max_it_out  = 200          !< maximum outer iterations
integer            :: re_eq_n_l         = 201         !< number of points of the Nprof(l) table
integer            :: re_eq_n_q_levels  = 80          !< number of psihat levels of the q evaluation
logical            :: re_eq_finite_pitch = .false.    !< use A_s with R*B_phi/B and mu-conserving v_par (not
                                                      !< yet implemented; the small-pitch default neglects
                                                      !< O((p_perp/p_par)^2 * dB/B))

! ------------------------------------------------------------------
! --- Per-class state (SI units; labels/axes in JOREK psi units)
! ------------------------------------------------------------------
integer             :: re_eq_n_class = 0
real*8, allocatable :: re_cl_ekin(:)    !< kinetic energy [eV]
real*8, allocatable :: re_cl_xi(:)      !< pitch p_par/p
real*8, allocatable :: re_cl_w(:)       !< weights, normalized to sum = 1
real*8, allocatable :: re_cl_gamma(:)   !< Lorentz factor
real*8, allocatable :: re_cl_vpar(:)    !< parallel velocity [m/s]
real*8, allocatable :: re_cl_alpha(:)   !< gamma m_e v_par / e [Wb/m]: A_s/e = alpha_s R - psi
real*8, allocatable :: re_cl_A_axis(:)  !< A_s/e at the class drift axis [Wb]
real*8, allocatable :: re_cl_A_edge(:)  !< A_s/e at the outboard midplane edge [Wb]
real*8, allocatable :: re_cl_R_axis(:)  !< R of the class drift axis [m]
real*8, allocatable :: re_cl_Z_axis(:)  !< Z of the class drift axis [m]
real*8, allocatable :: re_cl_edge_frac(:) !< carried-current fraction at Ahat > 0.95: how hard
                                          !< the beam edge sits against the loss boundary

!> common normalized profile function Nprof(l) [m^-2], uniform l grid in [0,1]
real*8, allocatable :: re_nprof_l(:), re_nprof(:)

!> target q profile table (with monotone-cubic slopes: a piecewise-LINEAR
!> target has kinks no smooth equilibrium q can match, which floors the
!> achievable q error at ~ curvature * spacing^2 of the table)
integer             :: re_eq_n_qt = 0
real*8, allocatable :: re_qt_psihat(:), re_qt_q(:), re_qt_slope(:)

!> outer iteration state
integer :: re_eq_outer_iter  = 0        !< current outer iteration (for logging)
logical :: re_eq_initialized = .false.  !< tables read and classes built
logical :: re_eq_labels_ready = .false. !< per-class labels valid for the present psi
real*8  :: re_eq_R_edge  = 0.d0         !< outboard midplane boundary radius [m]
real*8  :: re_eq_psi_bnd = 0.d0         !< boundary psi used in the labels
real*8  :: re_eq_q_err   = 1.d99        !< latest max|q/q_t - 1|
real*8  :: re_eq_I_now   = 0.d0         !< latest RE current [A]
!> best-iterate tracking / stagnation handling of the outer loop
!> psihat_n of the outermost CONTROLLABLE label (max over classes of the
!> Ahat = l_beam surface), published so equilibrium.f90 can size the q
!> evaluation grid to the label range instead of a hard-wired top level.
!> Zero until the first outer update has run; the caller falls back then.
!> Minimum share of the RE current, RELATIVE to the heaviest class, for a
!> class to count towards the controllable-range reductions in
!> re_eq_outer_update. Relative (not absolute) so it does not tighten as the
!> quadrature is refined. Chosen so that no class of a hand-written table, a
!> mono case, or the 8-node avalanche quadrature is ever excluded -- it only
!> suppresses the vanishing-weight endpoint nodes that appear at large
!> re_eq_n_alpha. NOT a namelist parameter: it is an internal guard, not a
!> modelling choice.
real*8, parameter   :: RE_EQ_CTL_WMIN = 1.d-2
real*8              :: re_eq_ph_beam_max = 0.d0
!> Achieved/target q amplitude from the last outer update, published for the
!> coil-scale control. This is the residual the coils have to close: with the
!> external field fixed, Nprof alone determines BOTH q and I_RE, so a uniform
!> q offset is not in the transplant's reach (measured: it sat at 0.9783 for
!> 20 outer iterations on the 100 keV free-boundary case).
real*8              :: re_eq_c_glob = 1.d0
!> RE current enclosed by the LCFS (psihat <= 1), against re_eq_I_now which is
!> the total over the whole domain. re_eq_I_RE pins the TOTAL, but q responds to
!> the enclosed part, and the two separate at high energy because drift surfaces
!> are not flux surfaces. Diagnostic only for now -- it decides whether the
!> residual q-amplitude difference between energies at matched LCFS geometry is
!> leaked current or internal flux-surface shape.
real*8              :: re_eq_I_lcfs = 0.d0
!> Size-control state. The actuators are x = (R_axis_ref, re_coil_ctl) and the
!> targets f = (LCFS_a, LCFS_kappa); with only the minor radius controlled this
!> degenerates to the 1x1 secant it started as.
!>
!> A 2x2 Jacobian rather than two independent loops, because the cross terms
!> are not small: measured on the 10 MeV JET case, the ~27 mm of R_axis_ref
!> needed to fix the minor radius moves kappa by 0.011, which is HALF the kappa
!> error being corrected. Two SISO loops would keep undoing each other.
!>
!> The Jacobian is MEASURED, never assumed: one probe per actuator fills a
!> column, and Broyden keeps it current after that. re_eq_R_ref_0 anchors the
!> setpoint excursion clamp, re_eq_ctl_ref scales the kappa actuator.
real*8              :: re_eq_J(2,2)    = 0.d0   !< df/dx, columns filled by probing
real*8              :: re_eq_x_prev(2) = 0.d0   !< actuators at the last call
real*8              :: re_eq_f_prev(2) = 0.d0   !< residuals they produced
integer             :: re_eq_nprobe    = 0      !< columns of re_eq_J filled so far
real*8              :: re_eq_R_ref_0 = 0.d0
real*8              :: re_eq_ctl_ref = 0.d0
!> Trust region on the step size, one radius per actuator. A fixed cap cannot
!> serve both channels: relative to its own natural scale the minor radius
!> needed 4% (one step) while the elongation needed 125% (25 steps, every one
!> of them pinned to the cap). The radius therefore adapts -- it grows while the
!> Jacobian's prediction keeps matching what actually happened, and shrinks when
!> it does not, so a well-behaved channel accelerates without letting a
!> badly-modelled one overshoot.
real*8              :: re_eq_trust(2) = 0.d0    !< current step limit per actuator
real*8              :: re_eq_pred(2)  = 0.d0    !< residual the last step predicted
logical             :: re_eq_have_pred = .false.
!> Is the size control actually running? Set by the caller when the
!> FREE-BOUNDARY phase starts, false everywhere else. re_eq_lcfs_a > 0 alone is
!> NOT the right test: the fixed-boundary phase has its boundary frozen by the
!> Dirichlet data, so the LCFS is whatever the input prescribes and no actuator
!> can move it. Making the size part of the convergence test there gives Phase 1
!> a criterion it can never satisfy, and it simply never converges.
logical             :: re_eq_size_active = .false.
integer             :: re_eq_n_qlast   = 0      !< last evaluated q profile, kept so it can be
real*8, allocatable :: re_eq_ph_last(:)         !< written out even when the run does NOT converge
real*8, allocatable :: re_eq_q_last(:)
!> Broyden history for the operator update. The step fed to the secant must be
!> the REALISED change of Nprof, not the one the solve intended:
!> re_eq_rescale_current runs every inner Picard iteration and strips the
!> UNIFORM component out of whatever the outer update proposed, so the intended
!> step claims a motion that never happened -- and the error is entirely in the
!> uniform direction. re_eq_N_prev is therefore snapshotted at the START of each
!> outer update, so the interval spanned matches the interval between the two
!> residual measurements.
real*8, allocatable :: re_eq_N_prev(:)      !< Nprof at the START of the previous outer update
real*8, allocatable :: re_eq_r_prev(:)      !< the residual it acted on, size n_lev
logical             :: re_eq_have_hist = .false.
real*8              :: re_eq_best_err_siz = 1.d99 !< best 2|a/a_t - 1| so far; only used when a target
                                                   !< LCFS is requested
real*8              :: re_eq_best_err_cur = 1.d99 !< best |I_RE/target - 1| so far; only used when the
                                                   !< total-current control is active
real*8              :: re_eq_best_err = 1.d99   !< best value of the COMBINED objective so far:
                                                 !< the worst of the in-beam q error and, when
                                                 !< active, the current and size errors. Combined
                                                 !< so the finishing pass cannot restore a state
                                                 !< that is best in q but wrong in size
                                                 !< (the controllable objective; the verdict
                                                 !<  uses the full-range error, see below)
real*8, allocatable :: re_eq_best_nprof(:)      !< Nprof of the best iterate
!> Radial setpoint that PRODUCED the best iterate. The equilibrium is a
!> function of (Nprof, external field) jointly, so restoring the profile
!> without the setpoint that went with it hands back a pair that was never
!> solved together, and the coil currents the restart stores would not be the
!> ones that produced the delivered profile.
real*8              :: re_eq_best_R_ref = 0.d0
real*8              :: re_eq_best_ctl   = 0.d0   !< and the elongation actuator with it
integer             :: re_eq_n_stall  = 0       !< outer iterations without improvement
logical :: re_eq_finishing     = .false.        !< best profile restored; final evaluation pass
logical :: re_eq_soft_accepted = .false.        !< finished above tol_q but below tol_q_soft
logical :: re_eq_reverted      = .false.        !< finishing: polish worsened q, best profile restored
logical :: re_eq_done          = .false.        !< finishing verdict rendered; the outer loop must stop
                                                !< (accepted OR given up -- read by the equilibrium driver)

integer, parameter :: RE_EQ_LOG_UNIT = 437  !< unit of re_eq_convergence.log

contains

!=======================================================================
!> Read the input tables, build the classes, write the startup log.
!> Called once (my_id == 0) at the beginning of the equilibrium solve.
subroutine re_eq_init(my_id)
  use phys_module, only: F0, R_geo, FF_coef, T_coef, num_ffprime, num_T
  implicit none
  integer, intent(in) :: my_id
  integer :: s
  real*8  :: B0, d_s

  if (re_eq_initialized) return

  if (my_id .ne. 0) then
    write(*,*) 'ERROR: re_eq_init must only be called on MPI task 0'
    stop 1
  endif

  if (re_eq_finite_pitch) then
    write(*,*) 'ERROR: re_eq_finite_pitch=.true. is not implemented yet; the'
    write(*,*) '       small-pitch form A_s = gamma m v_par R - e psi is used.'
    stop 1
  endif

  if ((trim(re_eq_map_mode) .ne. 'midplane') .and. &
      (trim(re_eq_map_mode) .ne. 'contour')) then
    write(*,*) 'ERROR: re_eq_map_mode must be ''midplane'' or ''contour'', got: ', &
               trim(re_eq_map_mode)
    stop 1
  endif

  ! --- Guard against a NaN trap in the ANALYTIC profile evaluations: the
  ! --- analytic FFprime and temperature routines divide by the shape widths
  ! --- (FF_coef(4)/(8), T_coef(4)) even when the profile amplitude is zero,
  ! --- so a pure-RE equilibrium (FF_0 = FF_1 = 0) needs those FINITE. This
  ! --- only applies when the analytic form is used: with a numerical profile
  ! --- from a file (ffprime_file / T_file -> num_ffprime / num_T set true in
  ! --- read_num_profiles) the shape coefficients are unused, so skip the guard.
  if (.not. num_ffprime) then
    if ((FF_coef(4) .eq. 0.d0) .or. (FF_coef(8) .eq. 0.d0)) then
      write(*,*) 'ERROR: re_eq: FF_coef(4) and FF_coef(8) must be nonzero even for'
      write(*,*) '       a zero-amplitude FFprime profile (FF_0=FF_1=0): the analytic'
      write(*,*) '       profile evaluation divides by them and yields NaN otherwise.'
      write(*,*) '       Use e.g. FF_coef(4)=0.03, FF_coef(5)=5., FF_coef(8)=1.'
      write(*,*) '       (Not needed when FFprime is read from ffprime_file.)'
      stop 1
    endif
  endif
  if ((.not. num_T) .and. (T_coef(4) .eq. 0.d0)) then
    write(*,*) 'ERROR: re_eq: T_coef(4) must be nonzero for the analytic temperature'
    write(*,*) '       profile (see the FF_coef note above). Not needed when the'
    write(*,*) '       temperature is read from T_file.'
    stop 1
  endif


  call re_eq_read_distribution(my_id)
  call re_eq_read_q_target(my_id)
  call re_eq_init_nprof(my_id)

  ! --- startup log: the per-class drift parameter d_s = gamma m v_par/(e B0 a)
  !     is the single most useful sanity number (Delta_s ~ d_s q / (r/a))
  B0 = abs(F0) / R_geo
  write(*,*) '*******************************************************'
  write(*,*) '*   kinetic RE drift-surface equilibrium (re_eq)      *'
  write(*,*) '*******************************************************'
  write(*,'(A,I4)')     '   number of RE classes : ', re_eq_n_class
  write(*,'(A,A)')      '   match mode           : ', trim(re_eq_match_mode)
  write(*,'(A,A)')      '   label map            : ', trim(re_eq_map_mode)
  if (re_eq_I_RE .ne. 0.d0) &
    write(*,'(A,ES12.4,A)') '   current held at      : ', re_eq_I_RE, ' A (exact, every inner iteration)'
  if (re_eq_absorbing_edge) then
    write(*,'(A)')      '   absorbing edge       : ON  (Nprof(Ahat=1) = 0;'
    write(*,'(A)')      '                          re_eq_edge_taper has no effect)'
  endif
  if (re_eq_lcfs_a .gt. 0.d0) then
    write(*,'(A,F9.5,A)') '   plasma radius scale  : ', re_eq_a_scale(), ' m (re_eq_lcfs_a)'
  else
    write(*,'(A,F9.5,A)') '   plasma radius scale  : ', re_eq_a_scale(), ' m (amin; set re_eq_lcfs_a'
    write(*,'(A)')        '                          if amin scales a domain boundary file)'
  endif
  write(*,*) '    s    E_kin[eV]      xi        weight     gamma      v_par[m/s]     d_s'
  do s = 1, re_eq_n_class
    d_s = re_cl_alpha(s) / (B0 * re_eq_a_scale())
    write(*,'(I5,ES13.4,F10.5,ES13.4,F10.3,ES15.6,ES12.3)') &
      s, re_cl_ekin(s), re_cl_xi(s), re_cl_w(s), re_cl_gamma(s), re_cl_vpar(s), d_s
  enddo

  open(RE_EQ_LOG_UNIT, file='re_eq_convergence.log', action='write', status='replace')
  call re_eq_log_header('fixed')

  re_eq_outer_iter  = 0
  re_eq_initialized = .true.

end subroutine re_eq_init


!=======================================================================
!> Read the RE momentum-space distribution table. One reader per format;
!> adding a new table format means adding one case here.
!> Format 'ekin_xi_w': one class per line, columns
!>   E_kin [eV]   xi = p_par/p   weight (relative, normalized internally),
!> '#' starts a comment.
!=======================================================================
!> Gauss-Legendre nodes and weights on [-1,1] (Newton iteration on the
!> Legendre polynomial, standard algorithm). Used to integrate the
!> continuous RE spectrum in ln(alpha): the integrand there is analytic, so
!> Gauss-Legendre converges spectrally and ~8 nodes are enough across 2.3
!> decades of momentum (measured; doc/stage0_results.md Part II).
subroutine re_eq_gauss_legendre(n, x, w)
  use constants, only: PI
  implicit none
  integer, intent(in)  :: n
  real*8,  intent(out) :: x(n), w(n)
  integer :: i, j, m, it
  real*8  :: z, z1, p1, p2, p3, pp
  real*8, parameter :: TOL = 1.d-14
  integer, parameter :: MAX_NEWTON = 100

  m = (n + 1) / 2                       ! roots are symmetric about 0
  do i = 1, m
    z = cos(PI * (dble(i) - 0.25d0) / (dble(n) + 0.5d0))   ! Chebyshev guess
    do it = 1, MAX_NEWTON
      p1 = 1.d0;  p2 = 0.d0
      do j = 1, n                       ! Legendre recurrence -> P_n(z)
        p3 = p2;  p2 = p1
        p1 = ((2.d0*dble(j) - 1.d0)*z*p2 - (dble(j) - 1.d0)*p3) / dble(j)
      enddo
      pp = dble(n) * (z*p1 - p2) / (z*z - 1.d0)             ! P_n'(z)
      z1 = z
      z  = z1 - p1/pp
      if (abs(z - z1) .le. TOL) exit
    enddo
    x(i)       = -z
    x(n+1-i)   =  z
    w(i)       = 2.d0 / ((1.d0 - z*z) * pp * pp)
    w(n+1-i)   = w(i)
  enddo

end subroutine re_eq_gauss_legendre


!=======================================================================
!> Build the RE classes as a QUADRATURE of the analytic avalanche momentum
!> spectrum, Embreus et al., J. Plasma Phys. 84 (2018) 905840519, eq. (2.17)
!> [a form of Fulop et al. 2006 generalized to remain valid near the
!> threshold field E -> E_c]:
!>
!>   f_RE(p,xi) = n_RE A(p) exp[-gamma/gamma_0 - A(p)(1+xi)]
!>                -------------------------------------------
!>                       2 pi m_e c gamma_0 p^2 (1 - e^{-2A})
!>
!>   A(p) = gamma (E/E_c + 1)/(Z_tot + 1),  gamma_0 = c_Z lnLambda,
!>   c_Z ~ sqrt(5 + Z_eff).
!>
!> The pitch factor is a normalized pdf on xi in [-1,1], so integrating over
!> pitch leaves simply
!>
!>   dn/du ~ exp(-gamma/gamma_0),   u = p/(m_e c),  gamma = sqrt(1 + u^2)
!>
!> an exponential in ENERGY. This routine implements that pitch-integrated
!> spectrum at a single representative pitch (the mono-pitch sub-stage); the
!> full pitch distribution arrives with the pitch ladder.
!>
!> The source integral being approximated is
!>   INT du f(u) v_par(u) Nprof(lhat(alpha(u)))
!> = INT dx [u f(u)] v_par(u) Nprof(...)          (x = ln u, du = u dx)
!> so the class weight is w_k = W_k u_k f(u_k) with W_k the x-quadrature
!> weight. The absolute normalization is irrelevant (weights are renormalized
!> by the caller, and I_RE is pinned in q_shape mode): only the SHAPE matters.
!>
!> Sign convention: the exponent -A(1+xi) peaks at xi = -1, i.e. the runaways
!> stream ANTI-parallel -- which matches the validated convention of this
!> module (xi = -0.99 -> j_phi > 0 -> q > 0).
!>
!> PITCH: the mono-pitch sub-stage assigns each quadrature node the MEAN pitch
!> of the Embreus pitch distribution at that momentum,
!>   <xi>(p) = [1 - e^{-2A}(1+2A)] / [A (1 - e^{-2A})] - 1   ->  1/A - 1
!> rather than a prescribed constant. That is the correct representative for
!> this purpose: the equilibrium sees only the current carried per unit alpha,
!> and <v_par> = <xi> v reproduces exactly that. The spread of alpha about the
!> mean at fixed p is what the pitch ladder will add.
subroutine re_eq_spectrum_classes(my_id, max_classes, n, e_out, xi_out, w_out, &
                                  n_alpha_in, zeff_in, ztot_in, e_over_ec_in,  &
                                  ln_lambda_in)
  use constants,  only: MASS_ELECTRON, SPEED_OF_LIGHT, EL_CHG
  implicit none
  integer, intent(in)  :: my_id, max_classes
  integer, intent(out) :: n
  real*8,  intent(out) :: e_out(max_classes), xi_out(max_classes), w_out(max_classes)
  ! optional overrides, used by the standalone unit test; production takes the
  ! namelist values
  integer, optional, intent(in) :: n_alpha_in
  real*8,  optional, intent(in) :: zeff_in, ztot_in, e_over_ec_in, ln_lambda_in

  integer :: n_alpha, k
  real*8  :: zeff, ztot, e_over_ec, ln_lambda, cZ, gamma0, mec2_eV
  real*8  :: u_lo, u_hi, x_lo, x_hi, u, gam, A, e2, xi_mean
  real*8, allocatable :: xq(:), wq(:)

  n_alpha   = re_eq_n_alpha
  zeff      = re_eq_av_zeff
  ztot      = re_eq_av_ztot
  e_over_ec = re_eq_av_e_over_ec
  ln_lambda = re_eq_av_lnlambda
  if (present(n_alpha_in))   n_alpha   = n_alpha_in
  if (present(zeff_in))      zeff      = zeff_in
  if (present(ztot_in))      ztot      = ztot_in
  if (present(e_over_ec_in)) e_over_ec = e_over_ec_in
  if (present(ln_lambda_in)) ln_lambda = ln_lambda_in

  if (n_alpha .lt. 2) then
    write(*,*) 'ERROR: re_eq: re_eq_n_alpha must be at least 2'
    stop 1
  endif
  if (n_alpha .gt. max_classes) then
    write(*,*) 'ERROR: re_eq: re_eq_n_alpha exceeds max_classes = ', max_classes
    stop 1
  endif
  if (ln_lambda .le. 0.d0) then
    write(*,*) 'ERROR: re_eq: re_eq_av_lnlambda must be positive'
    stop 1
  endif
  if (zeff .lt. 0.d0) then
    write(*,*) 'ERROR: re_eq: re_eq_av_zeff must be non-negative'
    stop 1
  endif
  if (ztot .lt. 0.d0) then
    write(*,*) 'ERROR: re_eq: re_eq_av_ztot must be non-negative'
    stop 1
  endif
  ! E/E_c < 1 is below the avalanche threshold: A would still be positive, so
  ! the formula returns a distribution, but it does not describe anything.
  if (e_over_ec .le. 1.d0) then
    write(*,*) 'ERROR: re_eq: re_eq_av_e_over_ec must exceed 1 ', &
               '(no avalanche below the threshold field)'
    stop 1
  endif

  cZ     = sqrt(5.d0 + zeff)
  gamma0 = cZ * ln_lambda

  ! --- momentum range, DERIVED from gamma_0 rather than exposed as two more
  !     namelist knobs: the spectrum is exp(-gamma/gamma_0), so an upper bound
  !     of 6 gamma_0 truncates it at e^-6 = 0.25 %, and the lower bound is
  !     placed at u = 1 (E_kin = 0.21 MeV), safely below the runaway region
  !     for any case of interest. Both are far outside where the weight lies.
  u_lo = 1.d0
  u_hi = 6.d0 * gamma0

  allocate(xq(n_alpha), wq(n_alpha))
  call re_eq_gauss_legendre(n_alpha, xq, wq)

  x_lo = log(u_lo);  x_hi = log(u_hi)
  mec2_eV = MASS_ELECTRON * SPEED_OF_LIGHT**2 / EL_CHG

  n = n_alpha
  do k = 1, n_alpha
    ! map the [-1,1] node onto [ln u_lo, ln u_hi]
    u   = exp(0.5d0*(x_hi - x_lo)*xq(k) + 0.5d0*(x_hi + x_lo))
    gam = sqrt(1.d0 + u*u)
    e_out(k) = (gam - 1.d0) * mec2_eV
    ! w = W_k * u * f(u), with f(u) = exp(-gamma/gamma_0)/gamma_0
    w_out(k) = 0.5d0*(x_hi - x_lo)*wq(k) * u * exp(-gam/gamma0) / gamma0
    ! representative pitch: the mean of the Embreus pitch distribution at
    ! this momentum. NEGATIVE, since the exponent -A(1+xi) peaks at xi = -1.
    A  = gam * (e_over_ec + 1.d0) / (ztot + 1.d0)
    e2 = exp(-2.d0*A)
    xi_mean = (1.d0 - e2*(1.d0 + 2.d0*A)) / (A * (1.d0 - e2)) - 1.d0
    xi_out(k) = xi_mean
  enddo

  deallocate(xq, wq)

  if (my_id .eq. 0) then
    write(*,'(A,I4,A)') '   avalanche spectrum (Embreus 2018 eq. 2.17): ', &
                        n_alpha, '-node Gauss-Legendre in ln(alpha)'
    write(*,'(A,F7.3,A,F8.3,A,F7.2,A)') &
      '     c_Z = ', cZ, ', gamma_0 = ', gamma0, &
      ' (characteristic energy ', (gamma0 - 1.d0)*mec2_eV*1.d-6, ' MeV)'
    write(*,'(A,ES11.4,A,ES11.4,A)') &
      '     E_kin range ', e_out(1), ' .. ', e_out(n_alpha), ' eV'
    write(*,'(A,F9.5,A,F9.5)') &
      '     mean pitch <xi> from ', xi_out(1), ' to ', xi_out(n_alpha)
  endif

end subroutine re_eq_spectrum_classes


subroutine re_eq_read_distribution(my_id)
  use tr_module
  use phys_module, only: F0
  implicit none
  integer, intent(in) :: my_id
  integer, parameter  :: max_classes = 10000
  integer :: iunit, ierr, n, ipos, s, n_bad
  real*8  :: cols(3), wsum, mec2_eV, cw_tot, cw_bad, cw_s, sgn_F0
  real*8  :: tmp_e(max_classes), tmp_xi(max_classes), tmp_w(max_classes)
  character(len=512) :: line

  ! --- populate (n, tmp_e, tmp_xi, tmp_w), either by reading a table or by
  !     generating a quadrature of a continuous spectrum. Everything below is
  !     SHARED: the two paths differ only in where the classes come from.
  select case (trim(re_eq_dist_format))

  case ('ekin_xi_w')
    iunit = 438
    open(iunit, file=trim(re_eq_dist_file), status='old', action='read', iostat=ierr)
    if (ierr .ne. 0) then
      write(*,*) 'ERROR: cannot open re_eq_dist_file: ', trim(re_eq_dist_file)
      stop 1
    endif

    n = 0
    do
      read(iunit,'(A)',iostat=ierr) line
      if (ierr .ne. 0) exit
      ipos = index(line, '#')
      if (ipos .gt. 0) line = line(1:ipos-1)
      if (len_trim(line) .eq. 0) cycle
      n = n + 1
      if (n .gt. max_classes) then
        write(*,*) 'ERROR: more than ', max_classes, ' classes in ', trim(re_eq_dist_file)
        stop 1
      endif
      read(line,*,iostat=ierr) cols
      if (ierr .ne. 0) then
        write(*,*) 'ERROR: expected 3 columns (E_kin[eV] xi weight) in ', &
                   trim(re_eq_dist_file), ' line: ', trim(line)
        stop 1
      endif
      tmp_e(n) = cols(1); tmp_xi(n) = cols(2); tmp_w(n) = cols(3)
    enddo
    close(iunit)

  case ('avalanche')
    ! Continuous spectrum: the classes are QUADRATURE NODES, not a sampling
    ! of the distribution. Nothing is read from disk.
    call re_eq_spectrum_classes(my_id, max_classes, n, tmp_e, tmp_xi, tmp_w)

  case default
    write(*,*) 'ERROR: unknown re_eq_dist_format: ', trim(re_eq_dist_format)
    write(*,*) '       known formats: ekin_xi_w (table), avalanche (generated)'
    stop 1
  end select

  if (n .eq. 0) then
    write(*,*) 'ERROR: no distribution classes found in ', trim(re_eq_dist_file)
    stop 1
  endif

  re_eq_n_class = n
  call tr_allocate(re_cl_ekin,  1, n, "re_cl_ekin",  CAT_GRID)
  call tr_allocate(re_cl_xi,    1, n, "re_cl_xi",    CAT_GRID)
  call tr_allocate(re_cl_w,     1, n, "re_cl_w",     CAT_GRID)
  call tr_allocate(re_cl_gamma, 1, n, "re_cl_gamma", CAT_GRID)
  call tr_allocate(re_cl_vpar,  1, n, "re_cl_vpar",  CAT_GRID)
  call tr_allocate(re_cl_alpha, 1, n, "re_cl_alpha", CAT_GRID)
  call tr_allocate(re_cl_A_axis,1, n, "re_cl_A_axis",CAT_GRID)
  call tr_allocate(re_cl_A_edge,1, n, "re_cl_A_edge",CAT_GRID)
  call tr_allocate(re_cl_R_axis,1, n, "re_cl_R_axis",CAT_GRID)
  call tr_allocate(re_cl_Z_axis,1, n, "re_cl_Z_axis",CAT_GRID)
  call tr_allocate(re_cl_edge_frac, 1, n, "re_cl_edge_frac", CAT_GRID)

  re_cl_ekin(1:n) = tmp_e(1:n)
  re_cl_xi(1:n)   = tmp_xi(1:n)

  ! --- checks and derived quantities
  wsum = sum(tmp_w(1:n))
  if (wsum .le. 0.d0) then
    write(*,*) 'ERROR: distribution weights must be positive in ', trim(re_eq_dist_file)
    stop 1
  endif
  re_cl_w(1:n) = tmp_w(1:n) / wsum

  do s = 1, n
    if (re_cl_ekin(s) .le. 0.d0) then
      write(*,*) 'ERROR: non-positive RE class energy in ', trim(re_eq_dist_file)
      stop 1
    endif
  enddo

  ! --- Derived per-class quantities.
  !
  !     SIGN OF F0. The input pitch xi = p_par/p is defined relative to the
  !     MAGNETIC FIELD, but everywhere downstream re_cl_vpar is used as a
  !     TOROIDAL quantity:
  !        j_phi = -e sum_s v_par,s n_s           (re_eq_source, re_eq_total_current)
  !        A_s/e = alpha_s R - psi,  alpha_s = gamma m v_par,s / e
  !     the latter being the canonical toroidal momentum, which is built from
  !     the toroidal velocity v_phi, not from v_par. For a strongly passing RE
  !        v_phi = xi v (bhat . e_phi) ~ xi v sign(F0),
  !     since |B_phi| >> |B_pol| and B_phi = F0/R. So the conversion from the
  !     field-aligned pitch to the toroidal velocity carries sign(F0).
  !
  !     Without this factor the module is only correct for F0 > 0 -- which is
  !     every case validated so far (HANDOFF Sec. 3: "F0>0, xi=-0.99 ->
  !     j_phi>0 -> q>0, I_RE>0"). With F0 < 0 it disagreed with the MARKER
  !     LOADER, which builds p = p_par * Bhat + ... and projects that onto
  !     e_phi, so the marker current follows B and does depend on sign(F0).
  !     The two then describe opposite current directions; the symptom is a
  !     negative w_factor = I_RE/I_unit in the loader, i.e. negative marker
  !     weights.
  !
  !     sgn_F0 = +1 leaves every F0 > 0 result BIT-IDENTICAL.
  sgn_F0 = sign(1.d0, F0)
  if ((my_id .eq. 0) .and. (sgn_F0 .lt. 0.d0)) then
    write(*,'(A)') ' re_eq: F0 < 0 -- the field-aligned pitch xi is converted to'
    write(*,'(A)') '        the toroidal velocity with sign(F0), so a given xi'
    write(*,'(A)') '        drives the OPPOSITE toroidal current to the F0 > 0 case.'
  endif

  mec2_eV = MASS_ELECTRON * SPEED_OF_LIGHT**2 / EL_CHG
  do s = 1, n
    re_cl_gamma(s) = 1.d0 + re_cl_ekin(s) / mec2_eV
    ! toroidal velocity component: field-aligned pitch projected on e_phi
    re_cl_vpar(s)  = sgn_F0 * re_cl_xi(s) * SPEED_OF_LIGHT &
                     * sqrt(1.d0 - 1.d0/re_cl_gamma(s)**2)
    re_cl_alpha(s) = re_cl_gamma(s) * MASS_ELECTRON * re_cl_vpar(s) / EL_CHG
  enddo

  re_cl_A_axis = 0.d0;  re_cl_A_edge = 0.d0
  re_cl_R_axis = 0.d0;  re_cl_Z_axis = 0.d0
  re_cl_edge_frac = 0.d0

  ! --- pitch validity window.
  !     re_eq_xi_min is a DIAGNOSTIC THRESHOLD, not a hard stop. The
  !     drift-surface label A_s = gamma m v_par R - e psi assumes alpha is
  !     constant along the orbit, which is exact only at mu = 0, so the ansatz
  !     degrades as |xi| falls. What matters is not how many classes sit below
  !     the threshold but how much CURRENT they carry -- so that is what is
  !     reported. Sub-percent means the strongly-passing assumption is
  !     quantitatively justified for this case; a large fraction is a real
  !     result about the case, not a reason to stop.
  !
  !     (It was previously a `stop 1`. That made every realistic pitch
  !     distribution unusable: the avalanche distribution's mean pitch is
  !     broad at low energy, and the fraction of current below |xi| = 0.9
  !     ranges from 0.5 % at E/E_c = 10, Z_tot = 1 to 57 % at E/E_c = 2,
  !     Z_tot = 10. Runs that used to succeed are unaffected -- only runs
  !     that used to abort now proceed, with this warning.)
  cw_tot = 0.d0;  cw_bad = 0.d0;  n_bad = 0
  do s = 1, n
    cw_s   = abs(re_cl_vpar(s) * re_cl_w(s))
    cw_tot = cw_tot + cw_s
    if (abs(re_cl_xi(s)) .lt. re_eq_xi_min) then
      cw_bad = cw_bad + cw_s
      n_bad  = n_bad + 1
    endif
  enddo
  if ((n_bad .gt. 0) .and. (my_id .eq. 0)) then
    write(*,'(A)')          ' WARNING: re_eq: classes below the pitch validity window'
    write(*,'(A,I5,A,I5,A,F8.4)') '          ', n_bad, ' of ', n, &
      ' classes have |xi| < re_eq_xi_min = ', re_eq_xi_min
    if (cw_tot .gt. 0.d0) then
      write(*,'(A,F8.3,A)') '          they carry ', 1.d2*cw_bad/cw_tot, &
        ' % of the RE current'
    endif
    write(*,'(A)')          '          The drift-surface ansatz assumes strongly passing REs'
    write(*,'(A)')          '          (constant alpha along the orbit, exact only at mu = 0).'
    write(*,'(A)')          '          Sub-percent here is quantitatively safe; a large'
    write(*,'(A)')          '          fraction means the result depends on out-of-scope orbits.'
  endif

end subroutine re_eq_read_distribution


!=======================================================================
!> Read the target q profile table: two columns psihat_n, q_t.
subroutine re_eq_read_q_target(my_id)
  use tr_module
  implicit none
  integer, intent(in) :: my_id
  integer, parameter  :: max_rows = 10000
  integer :: iunit, ierr, n, ipos
  real*8  :: cols(2), tmp_p(max_rows), tmp_q(max_rows)
  character(len=512) :: line

  iunit = 438
  open(iunit, file=trim(re_eq_q_file), status='old', action='read', iostat=ierr)
  if (ierr .ne. 0) then
    write(*,*) 'ERROR: cannot open re_eq_q_file: ', trim(re_eq_q_file)
    stop 1
  endif
  n = 0
  do
    read(iunit,'(A)',iostat=ierr) line
    if (ierr .ne. 0) exit
    ipos = index(line, '#')
    if (ipos .gt. 0) line = line(1:ipos-1)
    if (len_trim(line) .eq. 0) cycle
    n = n + 1
    if (n .gt. max_rows) then
      write(*,*) 'ERROR: more than ', max_rows, ' rows in ', trim(re_eq_q_file)
      stop 1
    endif
    read(line,*,iostat=ierr) cols
    if (ierr .ne. 0) then
      write(*,*) 'ERROR: expected 2 columns (psihat_n q) in ', trim(re_eq_q_file)
      stop 1
    endif
    tmp_p(n) = cols(1); tmp_q(n) = cols(2)
  enddo
  close(iunit)

  if (n .lt. 2) then
    write(*,*) 'ERROR: target q profile needs at least 2 rows: ', trim(re_eq_q_file)
    stop 1
  endif

  re_eq_n_qt = n
  call tr_allocate(re_qt_psihat, 1, n, "re_qt_psihat", CAT_GRID)
  call tr_allocate(re_qt_q,      1, n, "re_qt_q",      CAT_GRID)
  call tr_allocate(re_qt_slope,  1, n, "re_qt_slope",  CAT_GRID)
  re_qt_psihat(1:n) = tmp_p(1:n)
  re_qt_q(1:n)      = tmp_q(1:n)

  ! --- monotone-cubic slopes (Fritsch-Butland): harmonic mean of adjacent
  !     secants of the same sign, zero otherwise
  do ipos = 2, n-1
    cols(1) = (re_qt_q(ipos)   - re_qt_q(ipos-1)) / (re_qt_psihat(ipos)   - re_qt_psihat(ipos-1))
    cols(2) = (re_qt_q(ipos+1) - re_qt_q(ipos))   / (re_qt_psihat(ipos+1) - re_qt_psihat(ipos))
    if (cols(1)*cols(2) .gt. 0.d0) then
      re_qt_slope(ipos) = 2.d0*cols(1)*cols(2) / (cols(1) + cols(2))
    else
      re_qt_slope(ipos) = 0.d0
    endif
  enddo
  re_qt_slope(1) = (re_qt_q(2) - re_qt_q(1)) / (re_qt_psihat(2) - re_qt_psihat(1))
  re_qt_slope(n) = (re_qt_q(n) - re_qt_q(n-1)) / (re_qt_psihat(n) - re_qt_psihat(n-1))

end subroutine re_eq_read_q_target


!=======================================================================
!> Monotone-cubic (Hermite) evaluation of the target q at psihat, with
!> linear extrapolation on the end slopes outside the table range.
function re_eq_qt_eval(psihat) result(qval)
  implicit none
  real*8, intent(in) :: psihat
  real*8             :: qval, x, h, t, h00, h10, h01, h11
  integer            :: k
  ! --- outside the table: extrapolate LINEARLY on the end slope, do not
  !     clamp. Clamping pins q_t to its endpoint value, which for a target
  !     still rising steeply at the last point (dq/dpsihat ~ 7 on the
  !     JET-like hollow case, table ending at psihat = 0.99) is a spurious
  !     kink: the achieved q keeps climbing while the target goes flat, so
  !     the transplant reads a positive residual there and asks for edge
  !     current the target never demanded. The Hermite basis itself must NOT
  !     be used outside t in [0,1] -- it grows cubically -- hence the
  !     explicit branch. Intended for the marginal extrapolation implied by
  !     a table that stops just short of psihat = 1, not for long throws.
  if (psihat .le. re_qt_psihat(1)) then
    qval = re_qt_q(1) + re_qt_slope(1) * (psihat - re_qt_psihat(1))
    return
  endif
  if (psihat .ge. re_qt_psihat(re_eq_n_qt)) then
    qval = re_qt_q(re_eq_n_qt) &
         + re_qt_slope(re_eq_n_qt) * (psihat - re_qt_psihat(re_eq_n_qt))
    return
  endif
  x = psihat
  do k = 2, re_eq_n_qt
    if (x .le. re_qt_psihat(k)) exit
  enddo
  k = min(k, re_eq_n_qt)
  h = re_qt_psihat(k) - re_qt_psihat(k-1)
  t = (x - re_qt_psihat(k-1)) / h
  h00 = (1.d0 + 2.d0*t) * (1.d0 - t)**2
  h10 = t * (1.d0 - t)**2
  h01 = t*t * (3.d0 - 2.d0*t)
  h11 = t*t * (t - 1.d0)
  qval = h00*re_qt_q(k-1) + h10*h*re_qt_slope(k-1) &
       + h01*re_qt_q(k)   + h11*h*re_qt_slope(k)
end function re_eq_qt_eval


!=======================================================================
!> Piecewise-linear evaluation of the common profile function Nprof at the
!> label l, clipped to [0,1].
function re_eq_nprof_eval(l) result(nval)
  implicit none
  real*8, intent(in) :: l
  real*8             :: nval, x, dl
  integer            :: k
  x  = min(max(l, 0.d0), 1.d0)
  dl = re_nprof_l(2) - re_nprof_l(1)
  k  = min(int(x/dl) + 1, re_eq_n_l - 1)
  nval = re_nprof(k) + (re_nprof(k+1) - re_nprof(k)) * (x - re_nprof_l(k)) / dl
end function re_eq_nprof_eval


!=======================================================================
!> The multiplicative edge factor of the effective profile: the C1
!> smoothstep beam-edge envelope (current confined below re_eq_l_beam,
!> roll-off of width re_eq_l_beam_width) times the C1 smoothstep wall
!> taper (open drift orbits beyond lraw = 1 carry no current). Applied at
!> EVALUATION time, exactly once -- the stored Nprof table stays raw.
!> (Baking the envelope into the table is NOT idempotent: re-applying it
!> after every transplant update compounds to envelope^n and sharpens the
!> roll-off towards a step, which the transplant then fights.)
function re_eq_edge_factor(lraw) result(f)
  implicit none
  real*8, intent(in) :: lraw
  real*8             :: f, t
  f = 1.d0
  if (re_eq_l_beam .lt. 1.d0) then
    t = (lraw - (re_eq_l_beam - re_eq_l_beam_width)) &
        / max(re_eq_l_beam_width, 1.d-12)
    t = min(max(t, 0.d0), 1.d0)
    f = 1.d0 - t*t*(3.d0 - 2.d0*t)
  endif
  if (lraw .gt. 1.d0) then
    t = min((lraw - 1.d0) / max(re_eq_edge_taper, 1.d-12), 1.d0)
    f = f * (1.d0 - t*t*(3.d0 - 2.d0*t))
  endif
end function re_eq_edge_factor


!=======================================================================
!> d/dl of the edge factor (for the source derivatives).
function re_eq_edge_factor_deriv(lraw) result(df)
  implicit none
  real*8, intent(in) :: lraw
  real*8             :: df, t, w, f_env, f_tap, d_env, d_tap
  f_env = 1.d0;  d_env = 0.d0
  if (re_eq_l_beam .lt. 1.d0) then
    w = max(re_eq_l_beam_width, 1.d-12)
    t = (lraw - (re_eq_l_beam - w)) / w
    if ((t .gt. 0.d0) .and. (t .lt. 1.d0)) then
      f_env = 1.d0 - t*t*(3.d0 - 2.d0*t)
      d_env = -6.d0*t*(1.d0 - t) / w
    else if (t .ge. 1.d0) then
      f_env = 0.d0
    endif
  endif
  f_tap = 1.d0;  d_tap = 0.d0
  if (lraw .gt. 1.d0) then
    w = max(re_eq_edge_taper, 1.d-12)
    t = (lraw - 1.d0) / w
    if (t .lt. 1.d0) then
      f_tap = 1.d0 - t*t*(3.d0 - 2.d0*t)
      d_tap = -6.d0*t*(1.d0 - t) / w
    else
      f_tap = 0.d0
    endif
  endif
  df = d_env*f_tap + f_env*d_tap
end function re_eq_edge_factor_deriv


!=======================================================================
!> Nprof at the RAW (unclipped) label: the raw table times the edge factor
!> (beam envelope and wall taper). This function MUST be used wherever the
!> source density is evaluated (and its counterpart in
!> particles/initialisers/mod_re_equilibrium_init.f90 kept in sync).
function re_eq_nprof_at(lraw) result(nval)
  implicit none
  real*8, intent(in) :: lraw
  real*8             :: nval
  nval = re_eq_nprof_eval(lraw) * re_eq_edge_factor(lraw)
end function re_eq_nprof_at


!=======================================================================
!> Initial guess of Nprof from the target q in cylindrical approximation:
!>   q = r B0 / (R0 Btheta)  =>  I(r) = 2 pi r^2 B0 / (mu0 R0 q),
!>   j(r) = I'/(2 pi r) = (B0/(mu0 R0)) (2/q - (r/q^2) dq/dr)
!> evaluated analytically (a finite-difference I'/r blows up at the axis),
!> with the label approximated by the cylindrical psihat(r). A crude guess
!> only costs a few extra outer iterations.
subroutine re_eq_init_nprof(my_id)
  use tr_module
  use phys_module, only: F0, R_geo
  implicit none
  integer, intent(in) :: my_id
  integer, parameter  :: nr = 512
  integer :: i, k, ipass
  real*8  :: B0, r(nr), q(nr), ph(nr), Ienc(nr), Bth(nr), j(nr), dq_dr(nr)
  real*8  :: psi_pol, vbar, l, dl, a_pl

  call tr_allocate(re_nprof_l, 1, re_eq_n_l, "re_nprof_l", CAT_GRID)
  call tr_allocate(re_nprof,   1, re_eq_n_l, "re_nprof",   CAT_GRID)
  call tr_allocate(re_eq_best_nprof, 1, re_eq_n_l, "re_eq_best_nprof", CAT_GRID)
  do k = 1, re_eq_n_l
    re_nprof_l(k) = dble(k-1) / dble(re_eq_n_l - 1)
  enddo
  re_eq_best_err      = 1.d99
  re_eq_best_err_cur  = 1.d99
  re_eq_best_err_siz  = 1.d99
  re_eq_have_hist     = .false.
  re_eq_n_stall       = 0
  re_eq_finishing     = .false.
  re_eq_soft_accepted = .false.
  re_eq_reverted      = .false.
  re_eq_done          = .false.

  B0   = abs(F0) / R_geo
  a_pl = re_eq_a_scale()
  do i = 1, nr
    r(i)  = a_pl * dble(i) / dble(nr)
    ph(i) = (r(i)/a_pl)**2          ! first pass: psihat ~ (r/a)^2
  enddo

  do ipass = 1, 2
    do i = 1, nr
      ! use |q_t|: this cylindrical guess sets the current MAGNITUDE profile
      ! (Nprof >= 0), independent of the sign convention of q (which only
      ! reflects the current direction, i.e. the RE pitch sign). A negative
      ! q_t would otherwise give a negative j that is clamped to zero below.
      q(i)    = abs(re_eq_qt_eval(ph(i)))
      Ienc(i) = 2.d0*PI * r(i)**2 * B0 / (MU_ZERO * R_geo * q(i))
      Bth(i)  = MU_ZERO * Ienc(i) / (2.d0*PI * r(i))
    enddo
    ! cylindrical poloidal flux -> psihat(r) for the second pass
    psi_pol = 0.d0
    ph(1)   = 0.d0
    do i = 2, nr
      psi_pol = psi_pol + 0.5d0*(Bth(i)+Bth(i-1)) * (r(i)-r(i-1)) * R_geo
      ph(i)   = psi_pol
    enddo
    ph = ph / ph(nr)
  enddo

  do i = 2, nr-1
    dq_dr(i) = (q(i+1) - q(i-1)) / (r(i+1) - r(i-1))
  enddo
  dq_dr(1)  = dq_dr(2)
  dq_dr(nr) = dq_dr(nr-1)
  do i = 1, nr
    j(i) = B0 / (MU_ZERO * R_geo) * (2.d0/q(i) - r(i)*dq_dr(i)/q(i)**2)
  enddo
  ! Floor at a small POSITIVE fraction of the peak, not at zero. The
  ! cylindrical estimate j ~ 2/q - r q'/q^2 goes negative wherever q rises
  ! steeply, which a hollow target does by construction near the edge
  ! (measured: negative over psihat = 0.93..0.98 for the JET-like hollow q_t).
  ! A hard clip to zero is unrecoverable: the outer update is MULTIPLICATIVE,
  ! N -> N(1 + alpha u), so a label at exactly zero has a zero column in the
  ! response operator, no leverage, and stays dead for the whole run.
  ! That is invisible at high energy -- K smears over ~0.2 in psihat, so
  ! neighbouring labels cover the gap -- but at low energy K is nearly
  ! diagonal, each label owns its flux surface, and a dead label is a hole in
  ! the current profile that nothing can fill.
  j = max(j, 1.d-3 * maxval(j))

  ! --- Nprof^0(l) ~ R0 j(r(l)) / (e vbar), l approximated by psihat(r)
  vbar = abs(sum(re_cl_w(1:re_eq_n_class) * re_cl_vpar(1:re_eq_n_class)))
  do k = 1, re_eq_n_l
    l = re_nprof_l(k)
    ! invert ph(r): find first i with ph(i) >= l
    ! (no compound condition: Fortran .and. does not short-circuit, and
    !  ph(i-1) must not be evaluated for i = 1)
    i = nr
    do while (i .gt. 1)
      if (ph(i-1) .lt. l) exit
      i = i - 1
    enddo
    if (i .eq. 1) then
      re_nprof(k) = j(1)
    else
      re_nprof(k) = j(i-1) + (j(i)-j(i-1)) * (l-ph(i-1)) / (ph(i)-ph(i-1))
    endif
    re_nprof(k) = re_nprof(k) * R_geo / (EL_CHG * vbar)
  enddo

  ! --- optional: replace the SHAPE by a fluid RE density profile. The
  !     q-based guess above is still computed: its integral sets the
  !     amplitude, which matters only in full_q mode (q_shape rescales to
  !     re_eq_I_RE every inner iteration anyway).
  if (trim(re_eq_nprof_file) .ne. 'none') call re_eq_nprof_from_file()

  call re_eq_apply_beam_envelope()

end subroutine re_eq_init_nprof


!=======================================================================
!> Initial-guess Nprof SHAPE from a flux-surface-averaged RE density table
!> (re_eq_nprof_file), e.g. from a fluid RE run. Replaces the shape of the
!> q-based guess already in re_nprof, keeping its integral over the label.
!>
!> The label l is identified with Psi_N of the table: exact for a class
!> with negligible drift shift, and only the starting point of the q
!> iteration otherwise. Table content beyond Psi_N = 1 has no drift
!> surface to go to (the labels end at the loss boundary) and is dropped;
!> the dropped share is reported. A floor of 1e-3 of the peak is kept for
!> the same reason as in the q-based guess: the outer update is
!> multiplicative, so a label starting at exactly zero could never recover.
subroutine re_eq_nprof_from_file()
  implicit none
  integer, parameter :: max_rows = 100000
  integer :: iunit, ierr, n, ipos, k, i, ipass
  real*8  :: cols(2), x, w
  real*8, allocatable :: tp(:), tv(:)
  real*8  :: Nn(re_eq_n_l), Ns(re_eq_n_l), sum_q, sum_f, int_in, int_all, lost
  logical :: has_pos, has_neg
  character(len=1024) :: line

  allocate(tp(max_rows), tv(max_rows))
  iunit = 439
  open(iunit, file=trim(re_eq_nprof_file), status='old', action='read', iostat=ierr)
  if (ierr .ne. 0) then
    write(*,*) 'ERROR: cannot open re_eq_nprof_file: ', trim(re_eq_nprof_file)
    stop 1
  endif
  n = 0;  has_pos = .false.;  has_neg = .false.
  do
    read(iunit,'(A)',iostat=ierr) line
    if (ierr .ne. 0) exit
    ipos = index(line, '#')
    if (ipos .gt. 0) line = line(1:ipos-1)
    if (len_trim(line) .eq. 0) cycle
    read(line,*,iostat=ierr) cols
    if (ierr .ne. 0) then
      write(*,*) 'ERROR: re_eq: expected 2 columns (Psi_N n_RE) in ', trim(re_eq_nprof_file)
      stop 1
    endif
    n = n + 1
    if (n .gt. max_rows) then
      write(*,*) 'ERROR: more than ', max_rows, ' rows in ', trim(re_eq_nprof_file)
      stop 1
    endif
    if (n .gt. 1) then
      if (cols(1) .le. tp(n-1)) then
        write(*,*) 'ERROR: re_eq: Psi_N (column 1) must increase strictly in ', &
                   trim(re_eq_nprof_file)
        stop 1
      endif
    endif
    tp(n) = cols(1)
    tv(n) = cols(2)
    if (tv(n) .gt. 0.d0) has_pos = .true.
    if (tv(n) .lt. 0.d0) has_neg = .true.
  enddo
  close(iunit)
  if (n .lt. 2) then
    write(*,*) 'ERROR: re_eq_nprof_file needs at least 2 rows: ', trim(re_eq_nprof_file)
    stop 1
  endif
  ! a density is positive; a column of a single sign is taken by magnitude
  if (has_pos .and. has_neg) then
    write(*,'(A)') ' WARNING: re_eq: re_eq_nprof_file n_RE has both signs; negative'
    write(*,'(A)') '          values are clipped to zero before the floor is applied'
    tv(1:n) = max(tv(1:n), 0.d0)
  else
    tv(1:n) = abs(tv(1:n))
  endif

  ! --- share of the table beyond Psi_N = 1 (trapezoid in Psi_N; a proxy for
  !     the current share, exact only for a flux-surface-area weight ~ const)
  int_in = 0.d0;  int_all = 0.d0
  do i = 2, n
    w = 0.5d0 * (tv(i) + tv(i-1)) * (tp(i) - tp(i-1))
    int_all = int_all + w
    if (tp(i) .le. 1.d0) then
      int_in = int_in + w
    else if (tp(i-1) .lt. 1.d0) then
      int_in = int_in + w * (1.d0 - tp(i-1)) / (tp(i) - tp(i-1))
    endif
  enddo
  lost = 0.d0
  if (int_all .gt. 0.d0) lost = 1.d0 - int_in / int_all

  ! --- linear interpolation onto the label grid (end values held outside)
  do k = 1, re_eq_n_l
    x = re_nprof_l(k)
    if (x .le. tp(1)) then
      Nn(k) = tv(1)
    else if (x .ge. tp(n)) then
      Nn(k) = tv(n)
    else
      i = 2
      do while (tp(i) .lt. x)
        i = i + 1
      enddo
      Nn(k) = tv(i-1) + (tv(i) - tv(i-1)) * (x - tp(i-1)) / (tp(i) - tp(i-1))
    endif
  enddo
  deallocate(tp, tv)

  ! --- light smoothing against postproc noise (3 passes of [1/4,1/2,1/4],
  !     width ~ 1.5 label intervals)
  do ipass = 1, 3
    Ns = Nn
    do k = 2, re_eq_n_l - 1
      Ns(k) = 0.25d0*Nn(k-1) + 0.5d0*Nn(k) + 0.25d0*Nn(k+1)
    enddo
    Nn = Ns
  enddo

  if (maxval(Nn) .le. 0.d0) then
    write(*,*) 'ERROR: re_eq: re_eq_nprof_file gives no positive density inside Psi_N <= 1'
    stop 1
  endif
  Nn = max(Nn, 1.d-3 * maxval(Nn))

  sum_q = sum(re_nprof(1:re_eq_n_l))
  sum_f = sum(Nn)
  re_nprof(1:re_eq_n_l) = Nn * (sum_q / sum_f)

  write(*,'(A,A,A)')  '   initial Nprof guess  : shape from ', trim(re_eq_nprof_file), &
    ' (label = Psi_N)'
  if (lost .gt. 1.d-3) &
    write(*,'(A,F6.2,A)') '                          ', 100.d0*lost, &
      '% of the table (by Psi_N integral) lies beyond Psi_N = 1 and is dropped'
end subroutine re_eq_nprof_from_file


!=======================================================================
!> Shift the per-class labels to follow a uniform shift of psi.
!>
!> A_s/e = alpha_s R - psi, so psi -> psi - dpsi maps A -> A + dpsi for every
!> point, axis and loss boundary alike; the normalization denominator
!> A_edge - A_axis is unchanged and Ahat is invariant. Applying the shift
!> analytically is exact and avoids re-running the drift-axis search.
!>
!> Needed because the free-boundary solve shifts psi at every node by
!> psi_offset_freeb at the very end (equilibrium.f90; the shift is zero in the
!> fixed-boundary branch, which is why this never arose before). Anything that
!> evaluates the source AFTER that shift -- the zj fill and the marker hand-off
!> -- would otherwise combine the new psi with the old labels and land at
!> Ahat + psi_offset_freeb/(A_edge - A_axis), i.e. clipped past the beam edge.
subroutine re_eq_shift_labels(dpsi)
  implicit none
  real*8, intent(in) :: dpsi
  integer :: s
  if (.not. re_eq_labels_ready) return
  do s = 1, re_eq_n_class
    re_cl_A_axis(s) = re_cl_A_axis(s) + dpsi
    re_cl_A_edge(s) = re_cl_A_edge(s) + dpsi
  enddo
  re_eq_psi_bnd = re_eq_psi_bnd - dpsi
  ! Remember the accumulated offset. re_eq_write_output runs BEFORE the node
  ! psi data is actually shifted (equilibrium.f90: shift_labels at :718,
  ! write_output at :722, the node loop at :740), and ES is not refreshed in
  ! between -- so anything write_output recomputes from the grid, or reads
  ! from ES, is still in the OLD psi frame while the class table above is
  ! already in the new one. The offset lets write_output put both in the
  ! final frame. Fixed boundary never calls this, so dpsi = 0 there.
  re_eq_psi_shift = re_eq_psi_shift + dpsi
end subroutine re_eq_shift_labels


!=======================================================================
!> A of the last drift surface of a class that does NOT reach the loss
!> boundary: the extremum of A_s = alpha_s R - psi over the BOUNDARY nodes.
!>
!> A drift orbit is lost when its surface reaches the WALL (limiter /
!> divertor target), not when it crosses a flux surface, so the critical
!> label is a property of the boundary contour and of nothing else. Written
!> this way the definition makes NO assumption about the boundary: the
!> previous form (alpha * maxval(R) - ES%psi_bnd) is the special case
!> psi = psi_bnd all along the boundary and is reproduced EXACTLY there.
!>
!> That special case does not hold in general. On a vessel-shaped fixed
!> boundary (psi prescribed and varying along the contour) the old form is
!> over-restrictive by ~ |alpha| * (R range) / |psi_bnd - psi_axis|, i.e. it
!> truncates the beam inside the true last confined surface by an amount
!> that grows LINEARLY with the class energy -- 19% of the label range at
!> 10 MeV on the JET-like limiter test case, where it leaves an unphysical
!> current-free gap between the beam and the wall around the whole contour.
!> It also forced the diverted case to treat the SEPARATRIX as the loss
!> boundary, whereas a confined orbit may legitimately excurse into the
!> scrape-off layer.
!>
!> sgn < 0 means A has a MINIMUM at the drift axis and increases outwards,
!> so the confined surfaces are those below the boundary minimum (and the
!> other way round for sgn > 0). It is the same branch selector that
!> re_eq_find_drift_axis uses, keyed on psi and NOT on the sign of alpha:
!> alpha and the sign of j_phi (hence of psi_axis - psi_bnd) both follow
!> sign(v_par), so the two flips cancel and either pitch sign is handled.
function re_eq_A_edge_bnd(alpha, node_list, bnd_node_list) result(A_edge)
  use data_structure
  use equil_info, only: ES
  use mod_model_settings, only: var_psi
  implicit none
  real*8,                      intent(in) :: alpha
  type (type_node_list),       intent(in) :: node_list
  type (type_bnd_node_list),   intent(in) :: bnd_node_list
  real*8  :: A_edge, A_i, sgn
  integer :: i, iv

  sgn = 1.d0
  if (ES%psi_axis .gt. ES%psi_bnd) sgn = -1.d0     ! psi max at axis -> A min at axis

  A_edge = -sgn * 1.d99
  do i = 1, bnd_node_list%n_bnd_nodes
    iv   = bnd_node_list%bnd_node(i)%index_jorek
    A_i  = alpha * node_list%node(iv)%x(1,1,1) - node_list%node(iv)%values(1,1,var_psi)
    if (sgn * A_i .gt. sgn * A_edge) A_edge = A_i
  enddo

end function re_eq_A_edge_bnd


!=======================================================================
!> Update the per-class invariant labels: locate the drift axis of every
!> class (the extremum of A_s, displaced from the magnetic axis) and the
!> loss-boundary value (re_eq_A_edge_bnd). MUST be called every time psi
!> changes during the Picard iteration -- both move as psi converges.
subroutine re_eq_update_labels(my_id, node_list, element_list, bnd_node_list)
  use data_structure
  use equil_info, only: ES
  implicit none
  integer,                    intent(in) :: my_id
  type (type_node_list),      intent(in) :: node_list
  type (type_element_list),   intent(in) :: element_list
  type (type_bnd_node_list),  intent(in) :: bnd_node_list
  integer :: s, ifail
  real*8  :: R0s, Z0s, R_ax, Z_ax, A_ax

  ! --- outboard midplane edge radius. No longer used for the A_edge label
  !     normalization (that now comes from the boundary contour itself, see
  !     re_eq_A_edge_bnd); retained because the midplane label map scans out
  !     to it and the startup report quotes it.
  if (ES%xpoint .and. (ES%LCFS_a .gt. 0.d0)) then
    re_eq_R_edge = ES%LCFS_Rgeo + ES%LCFS_a
  else
    re_eq_R_edge = maxval(node_list%node(1:node_list%n_nodes)%x(1,1,1))
  endif
  re_eq_psi_bnd = ES%psi_bnd

  do s = 1, re_eq_n_class
    ! start the search from the previous drift axis (or the magnetic axis)
    if (re_eq_labels_ready) then
      R0s = re_cl_R_axis(s);  Z0s = re_cl_Z_axis(s)
    else
      R0s = ES%R_axis;        Z0s = ES%Z_axis
    endif
    call re_eq_find_drift_axis(node_list, element_list, re_cl_alpha(s), &
                               R0s, Z0s, R_ax, Z_ax, A_ax, ifail)
    if (ifail .ne. 0) then
      write(*,'(A,I4,A)') ' WARNING: re_eq: drift-axis search failed for class ', s, &
                          ' -- keeping previous axis'
      if (.not. re_eq_labels_ready) then
        write(*,*) 'ERROR: re_eq: no valid drift axis for class ', s
        stop 1
      endif
    else
      re_cl_R_axis(s) = R_ax
      re_cl_Z_axis(s) = Z_ax
      re_cl_A_axis(s) = A_ax
    endif
    re_cl_A_edge(s) = re_eq_A_edge_bnd(re_cl_alpha(s), node_list, bnd_node_list)
    if (abs(re_cl_A_edge(s) - re_cl_A_axis(s)) .le. 0.d0) then
      write(*,*) 'ERROR: re_eq: degenerate label normalization for class ', s
      stop 1
    endif
  enddo
  re_eq_labels_ready = .true.

end subroutine re_eq_update_labels


!=======================================================================
!> Locate the drift axis of one class: the interior extremum of
!> A(R,Z) = alpha R - psi. Coarse node scan for the extremal node, then a
!> local least-squares paraboloid fit of the nodal A values around it;
!> the fit gives the sub-element extremum position and value analytically.
!> The extremum type of A is opposite to psi's (A ~ -psi near the axis;
!> the alpha R term only shifts the extremum).
!>
!> This deliberately uses ONLY nodal data: point location (find_RZ) is
!> unreliable in the whole neighbourhood of the degenerate polar-grid
!> centre -- exactly where the drift axes of weakly-shifted classes live.
subroutine re_eq_find_drift_axis(node_list, element_list, alpha, R0, Z0, &
                                 R_ax, Z_ax, A_ax, ifail)
  use data_structure
  use equil_info, only: ES
  use mod_model_settings, only: var_psi
  implicit none
  type (type_node_list),    intent(in)  :: node_list
  type (type_element_list), intent(in)  :: element_list
  real*8,                   intent(in)  :: alpha    !< gamma m v_par/e of the class [Wb/m]
  real*8,                   intent(in)  :: R0, Z0   !< unused (kept for interface stability)
  real*8,                   intent(out) :: R_ax, Z_ax
  real*8,                   intent(out) :: A_ax     !< A/e at the drift axis [Wb]
  integer,                  intent(out) :: ifail

  integer, parameter :: n_fit_min = 10
  real*8  :: sgn, A_node, A_best, R_scan, Z_scan, r_fit, dx, dy, d2
  real*8  :: M(6,6), rhs(6), c(6), row(6), det, ddx, ddy, phn_raw
  integer :: i, k, l, n_fit, i_pass

  ifail = 0

  ! --- coarse node scan: extremum of A over the grid nodes; minimum if psi
  !     has its maximum at the axis and vice versa
  sgn = 1.d0
  if (ES%psi_axis .gt. ES%psi_bnd) sgn = -1.d0    ! psi max at axis -> A min
  A_best = -1.d99
  R_scan = R0;  Z_scan = Z0
  do i = 1, node_list%n_nodes
    ! diverted grid: the drift axis is interior, so skip open-region nodes
    ! (scrape-off / private flux, beyond the separatrix) as candidates --
    ! at large outboard R the alpha*R term can otherwise make A extremal on
    ! an open field line. Non-X-point path unchanged (ES%xpoint=.false.).
    if (ES%xpoint) then
      phn_raw = (node_list%node(i)%values(1,1,var_psi) - ES%psi_axis) &
                / (ES%psi_bnd - ES%psi_axis)
      if (phn_raw .gt. 1.d0 + 1.d-6) cycle
    endif
    A_node = sgn * (alpha * node_list%node(i)%x(1,1,1) - node_list%node(i)%values(1,1,var_psi))
    if (A_node .gt. A_best) then
      A_best = A_node
      R_scan = node_list%node(i)%x(1,1,1)
      Z_scan = node_list%node(i)%x(1,1,2)
    endif
  enddo

  ! --- least-squares paraboloid A ~ c1 + c2 x + c3 y + c4 x^2 + c5 xy + c6 y^2
  !     over the nodes within r_fit of the scan extremum (x = R-R_scan,
  !     y = Z-Z_scan); grow the radius until enough nodes participate
  r_fit = 0.05d0 * re_eq_a_scale()
  do i_pass = 1, 8
    M = 0.d0;  rhs = 0.d0;  n_fit = 0
    do i = 1, node_list%n_nodes
      dx = node_list%node(i)%x(1,1,1) - R_scan
      dy = node_list%node(i)%x(1,1,2) - Z_scan
      d2 = dx*dx + dy*dy
      if (d2 .gt. r_fit*r_fit) cycle
      n_fit  = n_fit + 1
      A_node = alpha * node_list%node(i)%x(1,1,1) - node_list%node(i)%values(1,1,var_psi)
      row = (/ 1.d0, dx, dy, dx*dx, dx*dy, dy*dy /)
      do k = 1, 6
        do l = 1, 6
          M(k,l) = M(k,l) + row(k)*row(l)
        enddo
        rhs(k) = rhs(k) + row(k)*A_node
      enddo
    enddo
    if (n_fit .ge. n_fit_min) exit
    r_fit = 2.d0 * r_fit
  enddo
  if (n_fit .lt. n_fit_min) then
    ifail = 1
    return
  endif

  call re_eq_solve6(M, rhs, c, ifail)
  if (ifail .ne. 0) return

  ! --- extremum of the paraboloid: grad = 0
  det = 4.d0*c(4)*c(6) - c(5)*c(5)
  if (abs(det) .le. 1.d-30) then
    ! degenerate fit: keep the scan node itself
    ddx = 0.d0;  ddy = 0.d0
  else
    ddx = (-2.d0*c(6)*c(2) + c(5)*c(3)) / det
    ddy = (-2.d0*c(4)*c(3) + c(5)*c(2)) / det
  endif
  ! clamp the displacement to the fit region
  if (abs(ddx) .gt. r_fit) ddx = sign(r_fit, ddx)
  if (abs(ddy) .gt. r_fit) ddy = sign(r_fit, ddy)

  R_ax = R_scan + ddx
  Z_ax = Z_scan + ddy
  A_ax = c(1) + c(2)*ddx + c(3)*ddy + c(4)*ddx*ddx + c(5)*ddx*ddy + c(6)*ddy*ddy

end subroutine re_eq_find_drift_axis


!=======================================================================
!> Solve a 6x6 linear system by Gaussian elimination with partial
!> pivoting (normal equations of the paraboloid fit).
subroutine re_eq_solve6(A_in, b_in, x, ifail)
  implicit none
  real*8,  intent(in)  :: A_in(6,6), b_in(6)
  real*8,  intent(out) :: x(6)
  integer, intent(out) :: ifail
  real*8  :: A(6,6), b(6), piv, fac
  integer :: i, j, k, ip

  A = A_in;  b = b_in;  ifail = 0
  do k = 1, 6
    ip = k
    do i = k+1, 6
      if (abs(A(i,k)) .gt. abs(A(ip,k))) ip = i
    enddo
    if (abs(A(ip,k)) .le. 1.d-300) then
      ifail = 4
      return
    endif
    if (ip .ne. k) then
      do j = 1, 6
        piv = A(k,j);  A(k,j) = A(ip,j);  A(ip,j) = piv
      enddo
      piv = b(k);  b(k) = b(ip);  b(ip) = piv
    endif
    do i = k+1, 6
      fac = A(i,k) / A(k,k)
      A(i,k:6) = A(i,k:6) - fac * A(k,k:6)
      b(i)     = b(i)     - fac * b(k)
    enddo
  enddo
  do k = 6, 1, -1
    x(k) = (b(k) - sum(A(k,k+1:6)*x(k+1:6))) / A(k,k)
  enddo
end subroutine re_eq_solve6


!=======================================================================
!> psi and its (R,Z) gradient at an arbitrary point, via element search
!> plus finite-element interpolation.
!>
!> Robustness: find_RZ legitimately fails (ifail=99) at degenerate points
!> of the element mapping -- most notably the polar-grid centre node, which
!> is exactly where the magnetic axis of a circular fixed-boundary case
!> sits, and points exactly on the domain boundary. Those locations are
!> measure-zero, so on failure the evaluation is retried at small spatial
!> offsets (1e-5 a, then 1e-3 a); the interpolation error introduced is
!> negligible for the axis search and the label map.
subroutine re_eq_grad_psi(node_list, element_list, R, Z, psi, dpsi_dR, dpsi_dZ, ifail)
  use data_structure
  use mod_interp, only: interp_PRZ
  use mod_model_settings, only: var_psi
  implicit none
  interface
    subroutine find_RZ(node_list,element_list,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
      use data_structure
      type (type_node_list)    :: node_list
      type (type_element_list) :: element_list
      real*8    :: R_find, Z_find, R_out, Z_out, s_out, t_out
      integer   :: ielm_out, ifail
    end subroutine find_RZ
  end interface
  type (type_node_list),    intent(in)  :: node_list
  type (type_element_list), intent(in)  :: element_list
  real*8,                   intent(in)  :: R, Z
  real*8,                   intent(out) :: psi, dpsi_dR, dpsi_dZ
  integer,                  intent(out) :: ifail

  integer :: i_elm, i_try
  real*8  :: R_out, Z_out, s, t, xjac, R_try, Z_try, eps
  real*8  :: P(1), P_s(1), P_t(1), P_phi(1)
  real*8  :: RR, R_s, R_t, ZZ, Z_s, Z_t
  ! offset pattern: the point itself, then 4 diagonal neighbours at two radii
  real*8, parameter :: off_R(9) = (/ 0.d0,  1.d0, -1.d0,  1.d0, -1.d0,  1.d0, -1.d0,  1.d0, -1.d0 /)
  real*8, parameter :: off_Z(9) = (/ 0.d0,  1.d0,  1.d0, -1.d0, -1.d0,  1.d0,  1.d0, -1.d0, -1.d0 /)

  do i_try = 1, 9
    eps = 1.d-5 * re_eq_a_scale()
    if (i_try .ge. 6) eps = 1.d-3 * re_eq_a_scale()
    R_try = R + off_R(i_try) * eps
    Z_try = Z + off_Z(i_try) * eps
    call find_RZ(node_list, element_list, R_try, Z_try, R_out, Z_out, i_elm, s, t, ifail)
    if (ifail .eq. 0) exit
  enddo
  if (ifail .ne. 0) return

  call interp_PRZ(node_list, element_list, i_elm, [var_psi], 1, s, t, 0.d0, &
                  P, P_s, P_t, P_phi, RR, R_s, R_t, ZZ, Z_s, Z_t)

  xjac = R_s*Z_t - R_t*Z_s
  if (abs(xjac) .le. 1.d-30) then
    ifail = 3
    return
  endif
  psi     = P(1)
  dpsi_dR = (  P_s(1)*Z_t - P_t(1)*Z_s) / xjac
  dpsi_dZ = (- P_s(1)*R_t + P_t(1)*R_s) / xjac

end subroutine re_eq_grad_psi


!=======================================================================
!> The RE contribution to the Grad-Shafranov current variable
!> zj = Delta* psi (JOREK convention), at one point (psi, R):
!>   S_RE = mu0 e sum_s v_par,s w_s Nprof(Ahat_s)
!> Note there is no explicit R factor left (the 1/R of the class density
!> cancels the R of the GS right-hand side); the element assembly adds
!> S_RE / R to its rhs integrand. This routine accumulates no diagnostics;
!> the beam-edge bookkeeping is done in re_eq_total_current on the grid.
function re_eq_source(psi, R) result(S)
  implicit none
  real*8, intent(in) :: psi, R
  real*8             :: S, lhat
  integer            :: is
  S = 0.d0
  do is = 1, re_eq_n_class
    lhat = (re_cl_alpha(is)*R - psi - re_cl_A_axis(is)) &
           / (re_cl_A_edge(is) - re_cl_A_axis(is))
    S = S + re_cl_vpar(is) * re_cl_w(is) * re_eq_nprof_at(lhat)
  enddo
  S = MU_ZERO * EL_CHG * S
end function re_eq_source


!=======================================================================
!> The RE source and its psi- and R-derivatives (for filling the current
!> variable zj and its derivative degrees of freedom after the solve).
!> The derivative of the piecewise-linear Nprof is its slope in the
!> containing interval (zero outside [0,1]).
subroutine re_eq_source_derivs(psi, R, S, dS_dpsi, dS_dR)
  implicit none
  real*8, intent(in)  :: psi, R
  real*8, intent(out) :: S, dS_dpsi, dS_dR
  real*8  :: lhat, denom, dl, slope, cw, Nval
  integer :: is, k
  S = 0.d0;  dS_dpsi = 0.d0;  dS_dR = 0.d0
  dl = re_nprof_l(2) - re_nprof_l(1)
  do is = 1, re_eq_n_class
    denom = re_cl_A_edge(is) - re_cl_A_axis(is)
    lhat  = (re_cl_alpha(is)*R - psi - re_cl_A_axis(is)) / denom
    cw    = re_cl_vpar(is) * re_cl_w(is)
    Nval  = re_eq_nprof_at(lhat)
    S     = S + cw * Nval
    ! d/dl of (raw table) * (edge factor): product rule
    if ((lhat .gt. 0.d0) .and. (lhat .lt. 1.d0)) then
      k     = min(int(lhat/dl) + 1, re_eq_n_l - 1)
      slope = (re_nprof(k+1) - re_nprof(k)) / dl * re_eq_edge_factor(lhat)
    else
      slope = 0.d0
    endif
    slope = slope + re_eq_nprof_eval(lhat) * re_eq_edge_factor_deriv(lhat)
    dS_dpsi = dS_dpsi + cw * slope * (-1.d0/denom)
    dS_dR   = dS_dR   + cw * slope * (re_cl_alpha(is)/denom)
  enddo
  S       = MU_ZERO * EL_CHG * S
  dS_dpsi = MU_ZERO * EL_CHG * dS_dpsi
  dS_dR   = MU_ZERO * EL_CHG * dS_dR
end subroutine re_eq_source_derivs


!=======================================================================
!> Total RE current [A] carried by the source on the present psi:
!>   I_RE = int j_phi dA = -e sum_s v_par,s w_s int Nprof(Ahat_s)/R dA
!> evaluated by Gaussian quadrature over all elements. Also refreshes the
!> per-class beam-edge fractions (carried current at Ahat > 0.95).
subroutine re_eq_total_current(my_id, node_list, element_list, I_RE)
  use mod_parameters, only: n_vertex_max, n_degrees
  use data_structure
  use gauss
  use basis_at_gaussian
  use mod_model_settings, only: var_psi
  use equil_info, only: ES
  implicit none
  integer,                  intent(in)  :: my_id
  type (type_node_list),    intent(in)  :: node_list
  type (type_element_list), intent(in)  :: element_list
  real*8,                   intent(out) :: I_RE

  integer :: i, iv, kv, kf, ms, mt, s
  real*8  :: x_g, y_g, x_s, x_t, y_s, y_t, eq_g, eq_s, eq_t
  real*8  :: xjac, wst, lhat, Nval
  real*8  :: I_cl(re_eq_n_class), edge_cl(re_eq_n_class), tot_cl(re_eq_n_class)
  real*8  :: I_in, dpsi, phn

  I_cl = 0.d0;  edge_cl = 0.d0;  tot_cl = 0.d0
  I_in = 0.d0
  dpsi = ES%psi_bnd - ES%psi_axis

  do i = 1, element_list%n_elements
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        x_g = 0.d0; x_s = 0.d0; x_t = 0.d0
        y_g = 0.d0; y_s = 0.d0; y_t = 0.d0
        eq_g = 0.d0
        do kv = 1, n_vertex_max
          iv = element_list%element(i)%vertex(kv)
          do kf = 1, n_degrees
            x_g = x_g + node_list%node(iv)%x(1,kf,1) * element_list%element(i)%size(kv,kf) * H(kv,kf,ms,mt)
            y_g = y_g + node_list%node(iv)%x(1,kf,2) * element_list%element(i)%size(kv,kf) * H(kv,kf,ms,mt)
            x_s = x_s + node_list%node(iv)%x(1,kf,1) * element_list%element(i)%size(kv,kf) * H_s(kv,kf,ms,mt)
            x_t = x_t + node_list%node(iv)%x(1,kf,1) * element_list%element(i)%size(kv,kf) * H_t(kv,kf,ms,mt)
            y_s = y_s + node_list%node(iv)%x(1,kf,2) * element_list%element(i)%size(kv,kf) * H_s(kv,kf,ms,mt)
            y_t = y_t + node_list%node(iv)%x(1,kf,2) * element_list%element(i)%size(kv,kf) * H_t(kv,kf,ms,mt)
            eq_g = eq_g + node_list%node(iv)%values(1,kf,var_psi) * element_list%element(i)%size(kv,kf) * H(kv,kf,ms,mt)
          enddo
        enddo
        xjac = x_s*y_t - x_t*y_s
        wst  = wgauss(ms) * wgauss(mt) * abs(xjac)
        do s = 1, re_eq_n_class
          lhat = (re_cl_alpha(s)*x_g - eq_g - re_cl_A_axis(s)) &
                 / (re_cl_A_edge(s) - re_cl_A_axis(s))
          Nval      = re_eq_nprof_at(lhat)
          I_cl(s)   = I_cl(s) - EL_CHG * re_cl_vpar(s) * re_cl_w(s) * Nval / x_g * wst
          ! Beam-edge bookkeeping: how much of the CARRIED current sits in the
          ! outermost 5% of the label range, i.e. how hard the beam edge is
          ! against the loss boundary. This REPLACES the former lost-current
          ! fraction, which accumulated the CLIPPED table -- re_eq_nprof_eval
          ! returns Nprof(1) for lhat > 1 -- over every Gauss point outside the
          ! beam. On a domain that extends past the plasma that sum is
          ! dominated by vacuum volume and is not a current fraction at all
          ! (it reported 0.64 on the JET-like limiter case, whose beam is
          ! entirely confined). With A_edge taken from the loss boundary,
          ! everything on lhat <= 1 is confined by construction: nothing is
          ! lost, so the quantity worth reporting is the edge sharpness.
          tot_cl(s) = tot_cl(s) + abs(Nval) / x_g * wst
          if (lhat .gt. 0.95d0) edge_cl(s) = edge_cl(s) + abs(Nval) / x_g * wst
          ! --- and the same current gated on the FLUX label instead of the
          !     drift label. The two differ by construction: a drift surface
          !     spans a range of psihat (|alpha|(R_out-R_in)/|dpsi|, about
          !     0.008 at 100 keV but 0.21 at 10 MeV), so at high energy a
          !     surface well inside Ahat = 1 can still cross psihat = 1 over
          !     part of its circumference. That current counts toward the
          !     pinned re_eq_I_RE but contributes nothing to the flux enclosed
          !     by the LCFS, and q responds to the enclosed current -- which is
          !     also the one an experiment measures.
          if (abs(dpsi) .gt. 0.d0) then
            phn = (eq_g - ES%psi_axis) / dpsi
            if (phn .le. 1.d0) &
              I_in = I_in - EL_CHG * re_cl_vpar(s) * re_cl_w(s) * Nval / x_g * wst
          endif
        enddo
      enddo
    enddo
  enddo

  do s = 1, re_eq_n_class
    if (tot_cl(s) .gt. 0.d0) then
      re_cl_edge_frac(s) = edge_cl(s) / tot_cl(s)
    else
      re_cl_edge_frac(s) = 0.d0
    endif
  enddo
  I_RE = sum(I_cl)
  re_eq_I_now = I_RE
  re_eq_I_lcfs = I_in

end subroutine re_eq_total_current


!=======================================================================
!> Rescale Nprof so that the RE current equals the prescribed re_eq_I_RE
!> (q_shape mode; called every Picard iteration).
subroutine re_eq_rescale_current(my_id, node_list, element_list)
  use data_structure
  implicit none
  integer,                  intent(in) :: my_id
  type (type_node_list),    intent(in) :: node_list
  type (type_element_list), intent(in) :: element_list
  real*8 :: I_now
  call re_eq_total_current(my_id, node_list, element_list, I_now)

  ! --- sign-consistency guard, the EARLY counterpart of the q-vs-q_t outcome
  !     check in re_eq_outer_update. Rescaling by a NEGATIVE factor is never a
  !     valid repair, and it fails SILENTLY: it puts |I_RE| exactly on target
  !     and leaves the source term (the PRODUCT v_par * N), and hence psi and
  !     q, completely correct -- so the first outer iteration converges
  !     normally and logs the right I_RE -- while Nprof is now negative
  !     everywhere. The positivity floor at the end of re_eq_operator_update
  !     then clips the whole table to zero in a single step, after which
  !     I_now = 0 pins it there for good (the abs(I_now) test below can no
  !     longer recover), the source vanishes, and every later inner Picard
  !     solve runs to its iteration limit. The outer update's outcome check
  !     cannot catch it either, precisely because with Nprof flipped the sign
  !     of q comes out right. So it has to be caught here, on the spot.
  if (re_eq_I_RE * I_now .lt. 0.d0) then
    if (my_id .eq. 0) then
      write(*,*) 'ERROR: re_eq: the RE current carried by the distribution has'
      write(*,*) '       the OPPOSITE sign to the requested re_eq_I_RE, so the'
      write(*,*) '       target cannot be reached by rescaling Nprof (which'
      write(*,*) '       must stay positive -- it is a particle number).'
      write(*,*) '       The current direction is set by'
      write(*,*) '         sign(j_phi) = -sign(xi) * sign(F0),'
      write(*,*) '       i.e. by BOTH the RE pitch xi in the distribution and'
      write(*,*) '       the sign of F0 -- so the required xi depends on the'
      write(*,*) '       sign of F0. Flip whichever is physically correct for'
      write(*,*) '       your scenario: the pitch xi in the distribution, the'
      write(*,*) '       sign of re_eq_I_RE, or the sign of F0.'
      write(*,'(A,ES12.4,A,ES12.4,A)') '        (re_eq_I_RE = ', re_eq_I_RE, &
        ', current carried by the distribution = ', I_now, ')'
    endif
    stop 1
  endif

  if (abs(I_now) .gt. 0.d0) then
    re_nprof = re_nprof * (re_eq_I_RE / I_now)
  endif
end subroutine re_eq_rescale_current


!=======================================================================
!> The label map psihat_m(l) for a class with invariant slope alpha: the
!> drift surface with label l crosses the midplane (Z of the class drift
!> axis) at R_out and R_in; the map takes the average
!>   psihat_m(l) = 0.5 * [psihat(R_out(l)) + psihat(R_in(l))].
!> This is a separate, swappable modelling choice. Handles the near-axis
!> degeneracy where both crossings sit on the same side of the magnetic
!> axis (strong drift shift) by falling back to the outboard branch.
subroutine re_eq_label_map(my_id, node_list, element_list, alpha, A_edge_in, &
                           n_lmap, l_values, psihat_m)
  use data_structure
  use equil_info, only: ES
  use mod_model_settings, only: var_psi
  implicit none
  integer,                  intent(in)  :: my_id
  type (type_node_list),    intent(in)  :: node_list
  type (type_element_list), intent(in)  :: element_list
  real*8,                   intent(in)  :: alpha    !< gamma m v_par/e of the class [Wb/m]
  real*8,                   intent(in)  :: A_edge_in !< loss-boundary A of this class
                                                     !< (re_eq_A_edge_bnd; passed in so the
                                                     !< map cannot re-derive it from the old
                                                     !< flux-surface-boundary assumption)
  integer,                  intent(in)  :: n_lmap
  real*8,                   intent(in)  :: l_values(n_lmap)
  real*8,                   intent(out) :: psihat_m(n_lmap)

  integer :: i, k, l, ifail, i_ax, np
  real*8  :: alpha_eff, R_ax, Z_ax, A_ax, A_edge, dpsi
  real*8  :: R_lo, R_hi, dR, dum1, dum2, lv, ph_out, ph_in, R_out_l, R_in_l
  real*8, allocatable :: Rg(:), psig(:), lhatg(:), phg(:)
  ! contour-map (nodal kernel regression) workspace
  real*8, parameter   :: RE_EQ_MAP_BW = 0.03d0   ! label bandwidth of the kernel
  real*8, allocatable :: lhat_n(:), phn_n(:)
  real*8              :: wsum, wnum, dd, wk, phn_raw

  alpha_eff = alpha

  ! --- shared setup: drift axis (label normalization) and the edge value
  call re_eq_find_drift_axis(node_list, element_list, alpha_eff, &
                             ES%R_axis, ES%Z_axis, R_ax, Z_ax, A_ax, ifail)
  if (ifail .ne. 0) then
    write(*,*) 'ERROR: re_eq_label_map: class drift axis not found'
    stop 1
  endif
  A_edge = A_edge_in
  dpsi   = ES%psi_bnd - ES%psi_axis

  ! === Contour-average label map (re_eq_map_mode = 'contour') ================
  ! Average psihat_n over the WHOLE drift surface A_s = const rather than over
  ! its two midplane crossings (the midplane branch below is the 2-point
  ! special case, Eq. 8). Nadaraya-Watson kernel regression of the nodal
  ! psihat_n on the nodal label lhat: uses NO point location (robust like the
  ! drift-axis finder) and represents all poloidal angles of the surface,
  ! which two midplane points do not in shaped geometry. Closed surfaces only
  ! (lhat <= 1.2); psihat_m(l) is forced monotone.
  if (trim(re_eq_map_mode) .eq. 'contour') then
    allocate(lhat_n(node_list%n_nodes), phn_n(node_list%n_nodes))
    do i = 1, node_list%n_nodes
      lhat_n(i) = (alpha_eff*node_list%node(i)%x(1,1,1)                        &
                   - node_list%node(i)%values(1,1,var_psi) - A_ax)            &
                  / (A_edge - A_ax)
      phn_raw   = (node_list%node(i)%values(1,1,var_psi) - ES%psi_axis) / dpsi
      phn_n(i)  = min(max(phn_raw, 0.d0), 1.d0)
      ! diverted grid: exclude open-region nodes (the scrape-off layer and
      ! the private-flux region sit beyond the separatrix, phn_raw > 1) so
      ! they cannot pull the contour average towards the open field lines.
      ! Flagged via the lhat > 1.2 cut used in the binning loop below. Only
      ! when X-point -- a limiter grid has no open region, and gating on
      ! ES%xpoint keeps the non-X-point path bit-identical.
      if (ES%xpoint .and. (phn_raw .gt. 1.d0 + 1.d-6)) lhat_n(i) = 1.d99
    enddo
    do k = 1, n_lmap
      wsum = 0.d0;  wnum = 0.d0
      do i = 1, node_list%n_nodes
        if (lhat_n(i) .gt. 1.2d0) cycle
        dd = (lhat_n(i) - l_values(k)) / RE_EQ_MAP_BW
        wk = exp(-0.5d0*dd*dd)
        wnum = wnum + wk*phn_n(i)
        wsum = wsum + wk
      enddo
      if (wsum .gt. 0.d0) then
        psihat_m(k) = min(max(wnum/wsum, 0.d0), 1.d0)
      else
        psihat_m(k) = min(max(l_values(k), 0.d0), 1.d0)
      endif
    enddo
    do k = 2, n_lmap
      if (psihat_m(k) .lt. psihat_m(k-1)) psihat_m(k) = psihat_m(k-1)
    enddo
    deallocate(lhat_n, phn_n)
    return
  endif

  ! === Midplane-average label map (default, Eq. 8) ===========================
  np = 400            ! midplane scan resolution (was re_eq_n_midplane;
                      ! a pure resolution knob that was never tuned)
  allocate(Rg(np), psig(np), lhatg(np), phg(np))

  ! --- midplane scan at the Z of the effective drift axis. Point location
  !     can fail near the degenerate polar-grid centre; such interior points
  !     are filled by linear interpolation between their valid neighbours
  !     (failed points at the ends of the scan get the boundary psi).
  R_lo = minval(node_list%node(1:node_list%n_nodes)%x(1,1,1))
  R_hi = re_eq_R_edge
  dR   = (R_hi - R_lo) / dble(np + 1)
  dpsi = ES%psi_bnd - ES%psi_axis
  do i = 1, np
    Rg(i) = R_lo + dR * dble(i)
    call re_eq_grad_psi(node_list, element_list, Rg(i), Z_ax, psig(i), dum1, dum2, ifail)
    if (ifail .ne. 0) psig(i) = 1.d99          ! mark for the fill below
  enddo
  do i = 1, np
    if (psig(i) .lt. 1.d98) cycle
    ! nearest valid neighbours left and right
    k = i - 1
    do while ((k .ge. 1) .and. (psig(max(k,1)) .gt. 1.d98))
      k = k - 1
    enddo
    l = i + 1
    do while ((l .le. np) .and. (psig(min(l,np)) .gt. 1.d98))
      l = l + 1
    enddo
    if ((k .ge. 1) .and. (l .le. np)) then
      psig(i) = psig(k) + (psig(l) - psig(k)) * (Rg(i) - Rg(k)) / (Rg(l) - Rg(k))
    else if (k .ge. 1) then
      psig(i) = psig(k)
    else if (l .le. np) then
      psig(i) = psig(l)
    else
      psig(i) = ES%psi_bnd
    endif
  enddo
  do i = 1, np
    lhatg(i) = (alpha_eff*Rg(i) - psig(i) - A_ax) / (A_edge - A_ax)
    phg(i)   = min(max((psig(i) - ES%psi_axis) / dpsi, 0.d0), 1.d0)
  enddo

  ! --- index of the effective drift axis on the scan
  i_ax = 1
  do i = 2, np
    if (abs(Rg(i) - R_ax) .lt. abs(Rg(i_ax) - R_ax)) i_ax = i
  enddo

  do k = 1, n_lmap
    lv = min(max(l_values(k), 1.d-9), 1.d0)

    ! outboard branch: lhat increases from ~0 at the drift axis to 1 at the edge
    R_out_l = Rg(np);  ph_out = phg(np)
    do i = i_ax, np-1
      if ((lhatg(i) - lv) * (lhatg(i+1) - lv) .le. 0.d0) then
        ph_out = phg(i) + (phg(i+1)-phg(i)) * (lv - lhatg(i)) / (lhatg(i+1) - lhatg(i))
        exit
      endif
    enddo

    ! inboard branch; may not reach the label for strong drift shifts
    ph_in = ph_out
    do i = i_ax, 2, -1
      if ((lhatg(i) - lv) * (lhatg(i-1) - lv) .le. 0.d0) then
        ph_in = phg(i) + (phg(i-1)-phg(i)) * (lv - lhatg(i)) / (lhatg(i-1) - lhatg(i))
        exit
      endif
    enddo

    psihat_m(k) = 0.5d0 * (ph_out + ph_in)
  enddo

  deallocate(Rg, psig, lhatg, phg)

end subroutine re_eq_label_map


!=======================================================================
!> Linear response operator K(i,k) = dI(psihat_i)/dN_k : the toroidal
!> current that unit weight of the k-th Nprof basis function puts INSIDE
!> the flux surface psihat_i.
!>
!> This is the object the label map (re_eq_label_map) approximates by a
!> single psihat per label. The source is EXACTLY linear in the Nprof
!> coefficients at fixed psi, so K needs no linearization: it is assembled
!> by binning every Gauss point into (its label interval, its flux level).
!> The edge factor is folded in, so K describes the current actually
!> present in the equilibrium (beam envelope and wall cut included).
!>
!> Why it matters: a drift surface is NOT a flux surface. It spans a RANGE
!> of psihat (~0.18 at 10 MeV) and threads a given flux surface only
!> PARTIALLY. Collapsing that to one psihat per label is what makes the
!> implicit inverse ill-conditioned and what leaves the outermost labels
!> free to absorb an arbitrary amplitude. K represents the partial coverage
!> exactly.
subroutine re_eq_response_operator(node_list, element_list, n_lev, ph_lev, K, Ktot)
  use mod_parameters, only: n_vertex_max, n_degrees
  use data_structure
  use equil_info, only: ES
  use gauss
  use basis_at_gaussian
  use mod_model_settings, only: var_psi
  implicit none
  type (type_node_list),    intent(in)  :: node_list
  type (type_element_list), intent(in)  :: element_list
  integer,                  intent(in)  :: n_lev
  real*8,                   intent(in)  :: ph_lev(n_lev)
  real*8,                   intent(out) :: K(n_lev, re_eq_n_l)
  real*8,                   intent(out) :: Ktot(re_eq_n_l)   !< same integral with NO flux cut:
                                                             !< the TOTAL current per unit N_k

  integer :: i, iv, kv, kf, ms, mt, s, j, kk, jb
  real*8  :: x_g, y_g, x_s, x_t, y_s, y_t, eq_g, xjac, wst
  real*8  :: lhat, lc, dl, frac, coef, phn, dpsi
  real*8  :: D(n_lev+1, re_eq_n_l)

  D    = 0.d0
  dl   = re_nprof_l(2) - re_nprof_l(1)
  dpsi = ES%psi_bnd - ES%psi_axis

  do i = 1, element_list%n_elements
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        x_g = 0.d0; x_s = 0.d0; x_t = 0.d0
        y_g = 0.d0; y_s = 0.d0; y_t = 0.d0
        eq_g = 0.d0
        do kv = 1, n_vertex_max
          iv = element_list%element(i)%vertex(kv)
          do kf = 1, n_degrees
            x_g = x_g + node_list%node(iv)%x(1,kf,1) * element_list%element(i)%size(kv,kf) * H(kv,kf,ms,mt)
            y_g = y_g + node_list%node(iv)%x(1,kf,2) * element_list%element(i)%size(kv,kf) * H(kv,kf,ms,mt)
            x_s = x_s + node_list%node(iv)%x(1,kf,1) * element_list%element(i)%size(kv,kf) * H_s(kv,kf,ms,mt)
            x_t = x_t + node_list%node(iv)%x(1,kf,1) * element_list%element(i)%size(kv,kf) * H_t(kv,kf,ms,mt)
            y_s = y_s + node_list%node(iv)%x(1,kf,2) * element_list%element(i)%size(kv,kf) * H_s(kv,kf,ms,mt)
            y_t = y_t + node_list%node(iv)%x(1,kf,2) * element_list%element(i)%size(kv,kf) * H_t(kv,kf,ms,mt)
            eq_g = eq_g + node_list%node(iv)%values(1,kf,var_psi) * element_list%element(i)%size(kv,kf) * H(kv,kf,ms,mt)
          enddo
        enddo
        xjac = x_s*y_t - x_t*y_s
        wst  = wgauss(ms) * wgauss(mt) * abs(xjac)

        ! flux bin: this point lies inside every level with ph_lev >= phn
        phn = (eq_g - ES%psi_axis) / dpsi
        jb  = 1
        do j = 1, n_lev
          if (ph_lev(j) .gt. phn) exit
          jb = j + 1
        enddo
        ! jb > n_lev means the point is outside every evaluated surface: it
        ! still contributes to the TOTAL current, so bin it into the overflow
        ! row rather than dropping it.
        do s = 1, re_eq_n_class
          lhat = (re_cl_alpha(s)*x_g - eq_g - re_cl_A_axis(s)) &
                 / (re_cl_A_edge(s) - re_cl_A_axis(s))
          lc   = min(max(lhat, 0.d0), 1.d0)
          coef = -EL_CHG * re_cl_vpar(s) * re_cl_w(s) &
                 * re_eq_edge_factor(lhat) / x_g * wst
          kk   = min(int(lc/dl) + 1, re_eq_n_l - 1)
          frac = lc/dl - dble(kk-1)
          D(jb, kk  ) = D(jb, kk  ) + coef * (1.d0 - frac)
          D(jb, kk+1) = D(jb, kk+1) + coef * frac
        enddo
      enddo
    enddo
  enddo

  do kk = 1, re_eq_n_l
    K(1,kk) = D(1,kk)
    do j = 2, n_lev
      K(j,kk) = K(j-1,kk) + D(j,kk)
    enddo
    Ktot(kk) = K(n_lev,kk) + D(n_lev+1,kk)
  enddo

end subroutine re_eq_response_operator


!=======================================================================
!> Outer update via the response operator.
!>
!> q ~ 1/I_enc (exact in the cylindrical limit; the same relation the
!> cumulative transplant and re_eq_init_nprof already assume), so the
!> enclosed current must be rescaled by q/q_t at every level. With
!> I(psihat) = K N exactly, and writing the update multiplicatively as
!> N -> N (1 + u) so positivity is preserved and u is dimensionless:
!>
!>     M u = q/q_t - 1,      M(i,k) = K(i,k) N_k / I_i
!>
!> solved as damped least squares with a second-difference smoothness
!> penalty of weight re_eq_op_lambda. The ill-posedness that the label map
!> hid in its null space becomes one explicit regularization parameter.
!>
!> With re_eq_absorbing_edge the constraint N(1) = 0 (u(n_l) = -1) is
!> imposed INSIDE the solve, so the neighbouring labels relax into a
!> roll-off. That is the difference from the cumulative path, where the
!> same flag can only zero the last table point afterwards and leaves a
!> one-interval cliff (which the finite elements then render as an
!> element-scale ripple of a few percent of the peak current).
!>
!> Solved through the normal equations with LAPACK dgesv: the system is
!> only re_eq_n_l square, and the regularization keeps it well conditioned.
subroutine re_eq_operator_update(node_list, element_list, n_lev, ph_lev, q_lev, c_amp)
  use data_structure
  implicit none
  type (type_node_list),    intent(in) :: node_list
  type (type_element_list), intent(in) :: element_list
  integer,                  intent(in) :: n_lev
  real*8,                   intent(in) :: ph_lev(n_lev), q_lev(n_lev), c_amp

  integer :: i, k, n_good, info, ipiv(re_eq_n_l)
  real*8  :: Kop(n_lev, re_eq_n_l), M(n_lev, re_eq_n_l), Ivec(n_lev), rhs(n_lev)
  real*8  :: Ktot(re_eq_n_l)
  real*8  :: L(re_eq_n_l, re_eq_n_l), AtA(re_eq_n_l, re_eq_n_l), Atb(re_eq_n_l)
  real*8  :: sts, bfac, Ms(n_lev), yv(n_lev), s_real(re_eq_n_l)
  real*8  :: u(re_eq_n_l), qt_at, wcon, umin, umax
  real*8  :: Bs(re_eq_n_l, re_eq_n_l), cs(re_eq_n_l), dl, n_ref, mu_s, nm, n0, np

  ! --- realised change of Nprof since the previous residual measurement
  if (.not. allocated(re_eq_N_prev)) allocate(re_eq_N_prev(re_eq_n_l), re_eq_r_prev(n_lev))
  s_real = 0.d0
  if (re_eq_have_hist) then
    do k = 1, re_eq_n_l
      if (re_eq_N_prev(k) .gt. 0.d0) &
        s_real(k) = re_nprof(k) / re_eq_N_prev(k) - 1.d0
    enddo
  endif
  re_eq_N_prev = re_nprof(1:re_eq_n_l)

  call re_eq_response_operator(node_list, element_list, n_lev, ph_lev, Kop, Ktot)

  Ivec = matmul(Kop, re_nprof(1:re_eq_n_l))
  M    = 0.d0;  rhs = 0.d0;  n_good = 0
  do i = 1, n_lev
    if (abs(Ivec(i)) .le. 0.d0) cycle
    n_good  = n_good + 1
    M(i,:)  = Kop(i,:) * re_nprof(1:re_eq_n_l) / Ivec(i)
    qt_at   = c_amp * re_eq_qt_eval(ph_lev(i))
    rhs(i)  = abs(q_lev(i)) / max(abs(qt_at), 1.d-30) - 1.d0
  enddo
  if (n_good .eq. 0) return

  ! second-difference smoothness operator (one-sided at the ends)
  L = 0.d0
  do k = 2, re_eq_n_l - 1
    L(k,k-1) =  1.d0;  L(k,k) = -2.d0;  L(k,k+1) = 1.d0
  enddo
  L(1,1) = -1.d0;  L(1,2) = 1.d0
  L(re_eq_n_l,re_eq_n_l-1) = 1.d0;  L(re_eq_n_l,re_eq_n_l) = -1.d0

  ! --- Broyden correction to the response matrix.
  !     M is assembled at FIXED psi, so it lacks the LCFS-moving term of the
  !     true outer-loop response. Applying step s changed the residual by dr
  !     where the model predicted -M s; the rank-1 (memoryless "good Broyden")
  !     update  M_eff = M + (-dr - M s) s^T / (s^T s)  satisfies M_eff s = -dr
  !     exactly, reproducing the observed response along the direction just
  !     explored, geometry included. No free parameter, no search dimension.
  !     Memoryless on purpose: M is rebuilt from K and Nprof every iteration,
  !     so an accumulated correction would not transfer. Damped so a small step
  !     cannot produce a huge correction.
  !     Its real value is NOT the ~10% in q error: without it the edge
  !     null-space polish in the finishing pass WORSENS the match, is reverted,
  !     and the rippled Nprof ships. With it the polish survives and the
  !     delivered profile is smooth -- which is what the edge current density
  !     actually depends on.
  if (re_eq_have_hist) then
    sts = dot_product(s_real, s_real)
    if (sts .gt. 1.d-30) then
      Ms  = matmul(M, s_real)
      yv  = -(rhs - re_eq_r_prev) - Ms
      bfac = 1.d0
      if (sqrt(dot_product(yv,yv)*sts) .gt. maxval(abs(M))*sts) &
        bfac = maxval(abs(M))*sts / max(sqrt(dot_product(yv,yv)*sts), 1.d-30)
      do i = 1, n_lev
        M(i,:) = M(i,:) + bfac * yv(i) * s_real / sts
      enddo
    endif
  endif

  AtA = matmul(transpose(M), M) + re_eq_op_lambda * matmul(transpose(L), L)
  Atb = matmul(transpose(M), rhs)

  ! --- Curvature penalty on the PROFILE (re_eq_smooth_len > 0).
  !     The L-term above penalises the curvature of the step u only, so its
  !     fixed point is the unregularised q match and whatever ripple q does
  !     not see stays in Nprof (there are fewer q levels than table points,
  !     so such directions always exist). Here the curvature of the UPDATED
  !     profile n (1 + u), n = Nprof/max(Nprof), is penalised instead:
  !
  !       (1/n_good) |M u - r|^2 + len^4 * dl * sum_k [ D (n (1+u)) ]_k^2
  !
  !     with D the second difference divided by dl^2, i.e. a discretisation
  !     of len^4 * int (n'')^2 dl. Both terms are means/integrals, so len
  !     keeps its meaning when re_eq_n_l or re_eq_n_q_levels change. It is
  !     linear in u:  D (n (1+u)) = cs + Bs u,  Bs = D diag(n),  cs = D n.
  !     The fixed point (u = 0) is then the stationary point of the
  !     regularised objective rather than of the q misfit alone.
  !     Rows that reach beyond the beam edge are skipped: the raw table is
  !     zeroed there (re_eq_apply_beam_envelope) and that cut is not
  !     curvature of the profile.
  if (re_eq_smooth_len .gt. 0.d0) then
    n_ref = maxval(re_nprof(1:re_eq_n_l))
    if (n_ref .gt. 0.d0) then
      dl   = re_nprof_l(2) - re_nprof_l(1)
      mu_s = re_eq_smooth_len**4 * dl * real(n_good,8)
      Bs   = 0.d0;  cs = 0.d0
      do k = 2, re_eq_n_l - 1
        if ((re_eq_l_beam .lt. 1.d0) .and. (re_nprof_l(k+1) .gt. re_eq_l_beam)) cycle
        nm = re_nprof(k-1) / n_ref / dl**2
        n0 = re_nprof(k)   / n_ref / dl**2
        np = re_nprof(k+1) / n_ref / dl**2
        Bs(k,k-1) = nm;  Bs(k,k) = -2.d0*n0;  Bs(k,k+1) = np
        cs(k)     = nm - 2.d0*n0 + np
      enddo
      AtA = AtA + mu_s * matmul(transpose(Bs), Bs)
      Atb = Atb - mu_s * matmul(transpose(Bs), cs)
    endif
  endif

  if (re_eq_absorbing_edge) then
    wcon = 1.d3 * max(maxval(abs(M)), 1.d0)
    AtA(re_eq_n_l,re_eq_n_l) = AtA(re_eq_n_l,re_eq_n_l) + wcon*wcon
    Atb(re_eq_n_l)           = Atb(re_eq_n_l)           - wcon*wcon
  endif

  call dgesv(re_eq_n_l, 1, AtA, re_eq_n_l, ipiv, Atb, re_eq_n_l, info)
  if (info .ne. 0) then
    write(*,'(A,I6,A)') ' WARNING: re_eq: operator solve failed (dgesv info = ', &
      info, '); Nprof left unchanged this iteration'
    return
  endif
  u = Atb

  ! same per-iteration bound as the transplant ratio clamp
  umin = 1.d0/re_eq_ratio_clamp - 1.d0
  umax = re_eq_ratio_clamp - 1.d0
  do k = 1, re_eq_n_l
    u(k) = min(max(u(k), umin), umax)
    re_nprof(k) = max(re_nprof(k) * (1.d0 + re_eq_alpha_out * u(k)), 0.d0)
  enddo

  ! history for the next iteration (the profile snapshot is taken at the top of
  ! this routine, not here -- see the note on re_eq_N_prev)
  re_eq_r_prev    = rhs
  re_eq_have_hist = .true.


end subroutine re_eq_operator_update

!=======================================================================
!> One outer q-matching update. Takes the q profile computed on psihat
!> levels (from determine_q_profile on the converged psi), builds the
!> transplant ratio through the label map and updates Nprof. Sets
!> converged = .true. when max|q/q_t - 1| < re_eq_tol_q over the
!> label-controllable psihat range.
!>
!> Numerically-motivated choices (validated in the M0 prototype, see
!> util/re_equilibrium_prototype/README.md):
!>  - default 'cumulative' transplant: C(l)=int_0^l Nprof dl' is multiplied
!>    by ratio^alpha and differentiated back (cylindrical-exact Newton
!>    direction; the literal 'pointwise' update converges ~15x slower),
!>  - the ratio is clamped to [1/re_eq_ratio_clamp, re_eq_ratio_clamp],
!>  - the log-ratio is smoothed with a [1/4,1/2,1/4] kernel,
!>  - q_now and q_t are evaluated at the SAME clamped psihat argument,
!>  - convergence is measured directly in q space on the diagnostic levels.
subroutine re_eq_outer_update(my_id, node_list, element_list, n_lev, ph_lev, q_lev, &
                              n_inner, converged)
  use data_structure
  use equil_info, only: ES
  ! local, not a module-level dependency: only the size-control bookkeeping
  ! needs the radial setpoint, and importing it here keeps
  ! mod_re_kinetic_equilibrium free of vacuum at module scope. No cycle --
  ! vacuum does not use this module.
  use vacuum, only: R_axis_ref, re_coil_ctl
  implicit none
  integer,                  intent(in)  :: my_id
  type (type_node_list),    intent(in)  :: node_list
  type (type_element_list), intent(in)  :: element_list
  integer,                  intent(in)  :: n_lev
  real*8,                   intent(in)  :: ph_lev(n_lev)  !< psihat_n of the q evaluation
  real*8,                   intent(in)  :: q_lev(n_lev)   !< q at those levels
  integer,                  intent(in)  :: n_inner        !< inner iterations used (for the log)
  logical,                  intent(out) :: converged

  integer :: k, i, s
  logical :: cur_active, improved, siz_active
  integer :: n_act
  real*8  :: phm(re_eq_n_l), phe, q_at, qt_at, ratio(re_eq_n_l), lr(re_eq_n_l)
  real*8  :: q_acc(re_eq_n_l), qt_acc(re_eq_n_l)
  real*8  :: cw(re_eq_n_class), cw_sum, cw_max, ph_beam_cl(re_eq_n_class)
  real*8  :: c_amp, num, den, err, err_ctl, I_now, ph_ctl_max, ph_beam, l_eff, err_cur
  real*8  :: err_siz, err_best
  real*8  :: c_glob
  real*8  :: qq

  re_eq_outer_iter = re_eq_outer_iter + 1

  ! keep the q profile just evaluated so re_eq_write_output can dump it even
  ! when the run gives up: re_eq_finalize stops the code before the standard
  ! qprofile.dat is written, leaving a failed run with no way to see WHERE the
  ! q match went wrong.
  if (.not. allocated(re_eq_ph_last)) allocate(re_eq_ph_last(n_lev), re_eq_q_last(n_lev))
  re_eq_n_qlast = n_lev
  re_eq_ph_last(1:n_lev) = ph_lev(1:n_lev)
  re_eq_q_last (1:n_lev) = q_lev (1:n_lev)

  call re_eq_total_current(my_id, node_list, element_list, I_now)

  ! --- per-class label maps, combined as a current-weighted geometric mean.
  !     A single effective-class map mis-models which psihat the update at
  !     label l controls when the class drift shifts differ strongly, and
  !     the outer iteration then oscillates near the edge (prototype
  !     finding, multi-class case with disparate energies).
  !     q and q_t are always evaluated at the SAME clamped argument.
  cw = abs(re_cl_w(1:re_eq_n_class) * re_cl_vpar(1:re_eq_n_class))
  cw_sum = sum(cw);  cw = cw / cw_sum
  ! --- Reference weight for the controllability reductions below. Those take
  !     a MAX over classes, which is weight-blind: a class carrying 1e-4 of
  !     the current would otherwise set the controllable range for the whole
  !     solve. That is harmless for a hand-written class table or a mono case
  !     (every class carries a comparable share) but not for a QUADRATURE:
  !     Gauss-Legendre clusters its nodes at the endpoints, so raising
  !     re_eq_n_alpha adds nodes with vanishing weight AND the most extreme
  !     drift shift. Measured on the avalanche spectrum, the outermost node
  !     carries 7.0e-3 of the current at n_alpha = 8 but only 7.6e-5 at 64.
  !     The controllable range then extends into surfaces the beam does not
  !     actually populate, q there is poorly determined, and the outer error
  !     stagnates instead of converging -- worse with MORE quadrature nodes.
  !
  !     The threshold is RELATIVE to the heaviest class, so it is independent
  !     of how many nodes the quadrature uses. At n_alpha = 8, and for every
  !     hand-written table and mono case, no class falls below it and the
  !     behaviour is unchanged.
  cw_max = maxval(cw(1:re_eq_n_class))
  lr = 0.d0;  q_acc = 0.d0;  qt_acc = 0.d0
  ph_ctl_max = ph_lev(1)
  do s = 1, re_eq_n_class
    call re_eq_label_map(my_id, node_list, element_list, re_cl_alpha(s), &
                         re_cl_A_edge(s), re_eq_n_l, re_nprof_l, phm)

    ! psihat of the controllable beam interior for this class: labels
    ! beyond re_eq_l_beam carry no current (vacuum annulus), and labels
    ! inside the envelope roll-off are equally uncontrollable (the envelope
    ! forces j -> 0 there). Ratio evaluations are clamped to the
    ! full-current region.
    if (re_eq_l_beam .ge. 1.d0) then
      l_eff = 1.d0
    else
      l_eff = max(re_eq_l_beam - re_eq_l_beam_width, 0.d0)
    endif
    ph_beam = phm(re_eq_n_l)
    do k = 2, re_eq_n_l
      if (re_nprof_l(k) .ge. l_eff) then
        ph_beam = phm(k-1) + (phm(k) - phm(k-1)) &
                  * (l_eff - re_nprof_l(k-1)) / (re_nprof_l(k) - re_nprof_l(k-1))
        exit
      endif
    enddo
    ph_beam_cl(s) = ph_beam

    do k = 1, re_eq_n_l
      phe   = min(max(phm(k), ph_lev(1)), min(ph_lev(n_lev), ph_beam))
      q_at  = re_eq_interp_q(n_lev, ph_lev, q_lev, phe)
      qt_at = re_eq_qt_eval(phe)
      ! transplant on the MAGNITUDE of q: the ratio |q|/|q_t| gives the
      ! correct update direction for either sign convention (q and q_t share
      ! a sign, enforced by the guard below). Clamping the raw signed values
      ! to 1e-30 would destroy a negative-q target (co-B_phi RE pitch).
      lr(k)     = lr(k)     + cw(s) * log(max(abs(q_at), 1.d-30) / max(abs(qt_at), 1.d-30))
      q_acc(k)  = q_acc(k)  + cw(s) * q_at
      qt_acc(k) = qt_acc(k) + cw(s) * qt_at
    enddo
    if (cw(s) .gt. RE_EQ_CTL_WMIN * cw_max) &
      ph_ctl_max = max(ph_ctl_max, min(ph_beam, ph_lev(n_lev)))
  enddo

  ! Publish the outermost controllable psihat so the NEXT outer iteration can
  ! build a q grid that reaches it. Without this the top q level sits at a
  ! fixed 0.985 while the labels run out to the Ahat = 1 surface (0.9888 on
  ! the 100 keV JET-like case): every label beyond the top level is evaluated
  ! at the SAME clamped argument above, so a band of outermost labels gets one
  ! identical, psihat-unresolved push, and with the absorbing edge pinning the
  ! last of them to zero that band shows up as a current bump at the plasma
  ! edge. One iteration of lag is harmless -- the labels move slowly and the
  ! grid is rebuilt every outer iteration.
  !     Same weight-blind-MAX issue as ph_ctl_max above: restrict to classes
  !     that actually carry current. cw_max itself always passes, so this is
  !     never empty.
  re_eq_ph_beam_max = 0.d0
  do s = 1, re_eq_n_class
    if (cw(s) .gt. RE_EQ_CTL_WMIN * cw_max) &
      re_eq_ph_beam_max = max(re_eq_ph_beam_max, ph_beam_cl(s))
  enddo

  ! --- sign-consistency guard: the equilibrium q and the target q_t must
  !     share a sign. The transplant can only match the MAGNITUDE |q| (the
  !     sign of q is not a free profile parameter). The sign of q is fixed by
  !     sign(q) = sign(j_phi) * sign(F0), i.e. by BOTH the RE current
  !     direction (the pitch xi in the distribution table) AND the toroidal
  !     field (sign of F0) -- so the pitch alone does not determine it. This
  !     guard checks the OUTCOME (sign of the solved q vs the target), so it
  !     is geometry- and F0-sign agnostic; it does not predict the right xi.
  !     On a mismatch no profile shaping can match q_t, so fail early and
  !     clearly instead of grinding to a large, irreducible error.
  if (re_eq_outer_iter .eq. 1) then
    if (sum(q_acc) * sum(qt_acc) .lt. 0.d0) then
      write(*,*) 'ERROR: re_eq: the equilibrium q has the OPPOSITE sign to the'
      write(*,*) '       target q_t. The sign of q is set by sign(current) *'
      write(*,*) '       sign(F0), i.e. by BOTH the RE pitch xi AND the sign of'
      write(*,*) '       F0 -- so the required xi depends on the sign of F0.'
      write(*,*) '       Make the two agree by flipping whichever is physically'
      write(*,*) '       correct for your scenario: the RE pitch xi, the sign of'
      write(*,*) '       F0, or the sign of the q_t table.'
      write(*,'(A,ES12.4,A,ES12.4,A)') '        (current-weighted mean q = ', &
        sum(q_acc), ', mean q_t = ', sum(qt_acc), ')'
      stop 1
    endif
  endif

  ! --- Where the beam edge actually sits in normalized flux. Reported for
  !     EVERY configuration (it used to be gated on l_beam < 1, so the
  !     default wall-limited case never showed it): with a drift-shifted
  !     label the Ahat = l_beam surface spans a RANGE of psihat_n and its
  !     mean can sit far inside the wall -- 0.90 on the 10 MeV hollow-q case
  !     -- which is exactly the flux region the outer loop then cannot
  !     control. ph_ctl_max is the top of the controllable range, so q above
  !     it is an OUTCOME, not a match.
  if (re_eq_outer_iter .eq. 1) then
    write(*,'(A,F7.4,A)') ' re_eq: beam-edge label l_beam = ', re_eq_l_beam, &
      '; per-class beam edge in normalized flux:'
    do s = 1, re_eq_n_class
      write(*,'(A,I4,A,F8.4,A,ES13.5)') '        class ', s, ':  psihat_n = ', &
        ph_beam_cl(s), '   A_edge [Wb] = ', re_cl_A_edge(s)
      if (ph_beam_cl(s) .gt. 0.98d0) &
        write(*,'(A)') '        WARNING: beam edge of this class is very close to the wall'
    enddo
    write(*,'(A,F8.4)') '        q is matched only below psihat_n = ', ph_ctl_max
  endif

  ! --- amplitude factor: 1 in full_q mode; least-squares shape amplitude in
  !     q_shape mode (the current is prescribed there, so only the shape of
  !     q can be matched; the achieved amplitude is reported)
  ! least-squares global amplitude of q against q_t. Needed in BOTH modes now:
  ! q_shape divides it out of the update, full_q uses it to drive the dilation
  ! control below.
  num    = sum(q_acc * qt_acc)
  den    = sum(qt_acc * qt_acc)
  c_glob = 1.d0
  if (abs(den) .gt. 0.d0) c_glob = num / den
  re_eq_c_glob = c_glob            ! published for the coil-scale control
  c_amp = 1.d0
  if (trim(re_eq_match_mode) .eq. 'q_shape') then
    c_amp = c_glob
    lr = lr - log(c_amp)
  endif

  ! Freeze the update factor beyond the control clamp to its value AT the
  ! clamp: labels in the beam-edge roll-off all map to (nearly) the same
  ! frozen psihat, and a kink in the update factor there differentiates
  ! (through the cumulative transplant) into a bump-dip pair in Nprof that
  ! the q-feedback cannot see and that accumulates over the outer
  ! iterations (observed as an overshoot/dip of the current density pinned
  ! at the beam edge, growing with FE resolution).
  if (re_eq_l_beam .lt. 1.d0) then
    l_eff = max(re_eq_l_beam - re_eq_l_beam_width, 0.d0)
    do k = 2, re_eq_n_l
      if (re_nprof_l(k) .gt. l_eff) then
        lr(k:re_eq_n_l) = lr(k-1)
        exit
      endif
    enddo
  endif

  do k = 1, re_eq_n_l
    ratio(k) = min(max(exp(lr(k)), 1.d0/re_eq_ratio_clamp), re_eq_ratio_clamp)
  enddo

  ! --- Convergence metric directly in q space, over the FULL evaluated
  !     psihat range. It used to be restricted to ph_lev(i) <= ph_ctl_max, on
  !     the reasoning that q above the beam-edge label is uncontrollable. That
  !     reasoning does not hold: ph_beam = phm(re_eq_n_l) and phm is forced
  !     monotone, so phm(k) <= ph_beam for every label and the clamp on the
  !     ratio evaluation above NEVER binds when l_beam = 1. The transplant is
  !     therefore already matching q across the whole label range, and
  !     restricting only the METRIC just hid the region where the match is
  !     worst -- reporting e.g. 7.9e-3 for a state whose true worst-case error
  !     was 9.1e-3, i.e. the difference between passing re_eq_tol_q and not.
  !     err_ctl is kept and reported alongside so the split stays visible.
  err     = 0.d0
  err_ctl = 0.d0
  do i = 1, n_lev
    qq  = q_lev(i) / (c_amp * re_eq_qt_eval(ph_lev(i)))
    err = max(err, abs(qq - 1.d0))
    if (ph_lev(i) .le. ph_ctl_max) err_ctl = max(err_ctl, abs(qq - 1.d0))
  enddo

  re_eq_q_err = err

  ! --- current-matching error, only when a target current is actually being
  !     requested (re_eq_I_RE nonzero). Without it the q error alone is
  !     the criterion, exactly as before.
  cur_active = (re_eq_I_RE .ne. 0.d0)
  err_cur    = 0.d0
  if (cur_active) err_cur = abs(abs(I_now)/abs(re_eq_I_RE) - 1.d0)

  ! --- Size error, on the same footing as the current error and active only
  !     when a target LCFS is actually requested. Without this the loop can
  !     and does declare success on the q shape alone while the plasma is the
  !     wrong size: measured on the 10 MeV free-boundary run, it converged on
  !     the first outer iteration with a = 0.71711 against a target of
  !     0.69489, i.e. 3.2% out. The factor 2 is the q ~ a^2 scaling -- a
  !     relative size error shows up as twice that relative q-amplitude error,
  !     so comparing 2*|a/a_t - 1| against re_eq_tol_q holds the amplitude to
  !     the same tolerance the q match is held to, without a second knob.
  siz_active = re_eq_size_active
  err_siz    = 0.d0
  if (siz_active .and. (ES%LCFS_a .gt. 0.d0)) &
    err_siz = 2.d0 * abs(ES%LCFS_a / re_eq_lcfs_a - 1.d0)
  ! The elongation feeds the q amplitude through the same route the minor
  ! radius does -- q ~ a^2 (1+kappa^2)/2 -- so it belongs in the same error,
  ! taking whichever channel is worse. d ln q / d ln kappa = 2 kappa^2/(1+kappa^2)
  ! is the weight, ~1.2 at kappa ~ 1.2, against 2 for the minor radius.
  ! Without this the loop converges on a with the shape still drifting: measured
  ! at matched a = 0.69489, kappa was 1.187 at 100 keV against 1.20741 at
  ! 10 MeV, worth 2.0% of q amplitude that nothing was watching.
  if (siz_active .and. (re_eq_lcfs_kappa .gt. 0.d0) .and. (ES%LCFS_kappa .gt. 0.d0)) &
    err_siz = max(err_siz, 2.d0 * ES%LCFS_kappa**2 / (1.d0 + ES%LCFS_kappa**2) &
                           * abs(ES%LCFS_kappa / re_eq_lcfs_kappa - 1.d0))

  ! All active criteria must be met: a run that matched q but is still far
  ! from the requested current, or the requested size, has not finished the
  ! job. Reuses re_eq_tol_q rather than introducing further tolerances.
  converged   = (err .lt. re_eq_tol_q)
  if (cur_active) converged = converged .and. (err_cur .lt. re_eq_tol_q)
  if (siz_active) converged = converged .and. (err_siz .lt. re_eq_tol_q)

  ! The single number the outer loop minimises: the worst active channel, all
  ! of them normalised against re_eq_tol_q. Used for best-iterate tracking and
  ! for the finishing pass's accept/revert decision, so those two always judge
  ! the same quantity. Computed here because the finishing branch below needs
  ! it too. With only q active it is err_ctl, i.e. the previous behaviour.
  err_best = err_ctl
  if (cur_active) err_best = max(err_best, err_cur)
  if (siz_active) err_best = max(err_best, err_siz)

  ! --- The two errors have DIFFERENT roles and must not be conflated:
  !       err     (full range)  -> the VERDICT: convergence and the soft
  !                               tolerance, so re_eq_tol_q means what it says
  !                               and no run can claim success on the strength
  !                               of a region that was never reported.
  !       err_ctl (in the beam) -> the OBJECTIVE: best-iterate tracking,
  !                               stagnation and revert-on-worsening.
  !     Driving the best-iterate/stall logic with the full-range error makes
  !     the solver trade away accuracy where the transplant HAS leverage in
  !     order to chase a residual it cannot move (the flux region only
  !     partially covered by the outermost drift surfaces). Measured on the
  !     mono 60 MeV prototype case: doing so degraded the achievable in-beam
  !     match from 2.4e-3 to 1.4e-2 and made the tail diverge. The full-range
  !     error there floors at ~1.2e-2 whatever the solver does, and the right
  !     response is to REPORT it rather than chase it.
  !
  !     WHY it floors: the map from Nprof(Ahat) to the enclosed current
  !     I(psihat) is a SMOOTHING operator. A drift surface spans a range of
  !     psihat -- |alpha| (R_out - R_in) / |psi_bnd - psi_axis|, about 0.18 at
  !     10 MeV -- and threads a given flux surface only partially, so
  !     structure in the target finer than that width lies outside the
  !     operator's effective range. The width scales with |alpha|, i.e. with
  !     the class ENERGY, which is why 20 MeV matches to 1e-4 and 60 MeV
  !     cannot. It has NOTHING to do with how many classes there are: both of
  !     the cases above are MONO-ENERGETIC, so nothing is being shared and a
  !     per-class Nprof would change nothing. (The multi-class disparity noted
  !     below is a genuine but SEPARATE effect.) The failure is also local:
  !     the gross shape of a target varying over ~0.5 in psihat is matched
  !     fine; it is the EDGE, where only the outermost -- and most smeared --
  !     labels reach, that cannot be resolved.
  ! --- best-iterate tracking and stagnation detection: exactly matching q_t
  !     can be outside the range of the ansatz -- through the smearing above,
  !     and additionally, for a MULTI-class distribution, because one common
  !     Nprof must serve strongly different class maps. Keep the best profile; when no
  !     longer improving, restore it and finish (the caller runs one more
  !     inner Picard pass on the restored profile, in which this routine
  !     only re-evaluates the error and decides on soft acceptance).
  if (re_eq_finishing) then
    ! --- Finishing pass: render the final verdict on this candidate. The
    !     first candidate is the polished best profile; the edge polish is
    !     nearly q-invisible in the circular geometry it was tuned for, but
    !     with a less accurate label map (e.g. shaped plasmas) the structure
    !     it removes can carry real q information, so the polish may WORSEN
    !     the match. In that case revert to the unpolished best profile and
    !     re-converge once more, then accept that -- the polish must never
    !     lose a match the transplant had already achieved.
    if ((.not. re_eq_reverted) .and. (err_best .gt. re_eq_best_err)) then
      write(*,'(A,ES10.2,A,ES10.2,A)') &
        ' re_eq: the edge polish worsened the objective (', re_eq_best_err, &
        ' -> ', err_best, '); reverting to the unpolished best profile'
      re_nprof(1:re_eq_n_l) = re_eq_best_nprof(1:re_eq_n_l)
      if (re_eq_size_active) then
        R_axis_ref  = re_eq_best_R_ref
        re_coil_ctl = re_eq_best_ctl
      endif
      call re_eq_apply_beam_envelope()
      re_eq_reverted = .true.
      call re_eq_log_line(n_inner, err, err_siz, siz_active, I_now)
      return                          ! caller re-converges psi on the best profile
    endif
    if (.not. converged) then
      if ((err .lt. re_eq_tol_q_soft) .and. &
          ((.not. cur_active) .or. (err_cur .lt. re_eq_tol_q_soft)) .and. &
          ((.not. siz_active) .or. (err_siz .lt. re_eq_tol_q_soft))) then
        write(*,'(A)')        ' WARNING: re_eq: q matching stagnated above re_eq_tol_q;'
        write(*,'(A,ES10.2)') '          accepted at the soft tolerance with max|q/q_t-1| = ', err
        write(*,'(A)')        '          (a drift surface spans a RANGE of psihat, so Nprof cannot'
        write(*,'(A)')        '          resolve target structure finer than that width -- worst at the'
        write(*,'(A)')        '          edge, and growing with class energy; see the module header)'
        converged = .true.
        re_eq_soft_accepted = .true.
      endif
    endif
    ! Terminal: the finishing candidate has been judged (accepted or not).
    ! Nprof is frozen in this branch, so further outer iterations would only
    ! re-converge and re-evaluate the identical state -- stop the loop here.
    re_eq_done = .true.
    call re_eq_log_line(n_inner, err, err_siz, siz_active, I_now)
    return
  endif
  ! --- Best-iterate tracking runs on the COMBINED objective, not on q alone.
  !     All three errors are already normalised against re_eq_tol_q, so the
  !     worst of them is the right thing to minimise, and it is exactly what
  !     the convergence test asks for.
  !
  !     Why not q alone (as it used to be): a size step deliberately trades q
  !     error for size progress -- one step moved a by 12 mm and put q_err up
  !     from 4.3e-3 to 7.7e-3 -- so the stored profile would never be updated
  !     on those iterations, and the finishing pass would restore the ORIGINAL,
  !     wrong-size state at the end. That is the same reversion that threw away
  !     the first good size step, reached by a different route: blocking the
  !     control during the finishing pass fixes what RUNS there, not what the
  !     pass restores TO.
  !
  !     With only q active this reduces to the previous behaviour exactly.
  improved = (err_best .lt. 0.98d0 * re_eq_best_err)
  if (improved) then
    re_eq_best_err = err_best
    re_eq_best_nprof(1:re_eq_n_l) = re_nprof(1:re_eq_n_l)
    ! the setpoint that produced this profile: the equilibrium is a function of
    ! the pair, so they must be restored together
    if (re_eq_size_active) then
      re_eq_best_R_ref = R_axis_ref
      re_eq_best_ctl   = re_coil_ctl
    endif
  endif
  ! Stagnation additionally must not fire while any INDIVIDUAL channel is still
  ! improving, even when the combined worst-case has not moved: the early phase
  ! legitimately trades one against another, and a counter that ignored that
  ! would abort the run mid-way.
  if (cur_active) then
    if (err_cur .lt. 0.98d0 * re_eq_best_err_cur) improved = .true.
    re_eq_best_err_cur = min(re_eq_best_err_cur, err_cur)
  endif
  if (siz_active) then
    if (err_siz .lt. 0.98d0 * re_eq_best_err_siz) improved = .true.
    re_eq_best_err_siz = min(re_eq_best_err_siz, err_siz)
  endif
  if (improved) then
    re_eq_n_stall = 0
  else
    re_eq_n_stall = re_eq_n_stall + 1
  endif

  write(*,'(A,I4,A,ES11.3,A,ES13.5,A,ES10.2)') &
    ' re_eq outer ', re_eq_outer_iter, ':  max|q/q_t-1| = ', err, &
    '   I_RE [A] = ', I_now, '   max edge fraction = ', maxval(re_cl_edge_frac)
  write(*,'(A,ES11.3,A,F7.4,A)') &
    '                (within the beam-edge label range: ', err_ctl, &
    ', i.e. psihat_n <= ', ph_ctl_max, ')'
  if (cur_active) &
    write(*,'(A,ES11.3,A,ES12.4,A)') '                |I_RE/target - 1| = ', err_cur, &
      '   (target ', re_eq_I_RE, ' A)'
  ! Total vs LCFS-enclosed RE current. They coincide when drift surfaces follow
  ! flux surfaces and separate when they do not, so the gap is a direct measure
  ! of how much of the pinned current sits outside the boundary and therefore
  ! does not act on q.
  if (abs(I_now) .gt. 0.d0) &
    write(*,'(A,ES13.5,A,F8.4,A)') '                I_RE inside LCFS  = ', re_eq_I_lcfs, &
      '   (', 100.d0*(1.d0 - re_eq_I_lcfs/I_now), '% of the total lies outside)'
  if (siz_active) then
    write(*,'(A,ES11.3,A,F9.5,A,F9.5,A)') '                geometry error    = ', err_siz, &
      '   (a = ', ES%LCFS_a, ', target ', re_eq_lcfs_a, ' m)'
    if (re_eq_lcfs_kappa .gt. 0.d0) &
      write(*,'(A,F9.5,A,F9.5,A)') '                                        (kappa = ', &
        ES%LCFS_kappa, ', target ', re_eq_lcfs_kappa, ')'
  endif
  write(*,'(A,F10.5)') '                q amplitude (achieved/target) = ', c_glob
  if (re_eq_smooth_len .gt. 0.d0) then
    write(*,'(A,ES11.3,A,F7.4,A)') '                Nprof roughness   = ', re_eq_nprof_roughness(), &
      '   (rms n'''', n = Nprof/max; smoothing length ', re_eq_smooth_len, ')'
  else
    write(*,'(A,ES11.3,A)') '                Nprof roughness   = ', re_eq_nprof_roughness(), &
      '   (rms n'''', n = Nprof/max; re_eq_smooth_len = 0, not penalised)'
  endif
  if (maxval(re_cl_edge_frac) .gt. 2.d-1) &
    write(*,'(A,ES10.2,A)') ' WARNING: re_eq: ', maxval(re_cl_edge_frac), &
      ' of the current of the worst class is carried on the outermost 5% of'  // &
      ' the label range: the beam edge is hard against the loss boundary'

  call re_eq_log_line(n_inner, err, err_siz, siz_active, I_now)

  if (converged .or. (re_eq_n_stall .ge. 15) .or. (re_eq_outer_iter .ge. re_eq_max_it_out)) then
    ! --- enter the finishing pass: take the best profile, remove the
    !     null-space ripple of Nprof near the controllability edge (nearly
    !     invisible to q, but it imprints element-scale-looking oscillations
    !     on the edge current density), re-converge psi once more, and give
    !     the final verdict on that state
    if (re_eq_best_err .lt. err_best) then
      re_nprof(1:re_eq_n_l) = re_eq_best_nprof(1:re_eq_n_l)
      if (re_eq_size_active) then
        R_axis_ref  = re_eq_best_R_ref
        re_coil_ctl = re_eq_best_ctl
      endif
    endif
    call re_eq_smooth_nprof()          ! includes the beam-edge table hygiene
    write(*,'(A,I4,A,ES10.2)') ' re_eq: finishing after ', re_eq_outer_iter, &
      ' outer iterations (best objective = ', min(re_eq_best_err, err_best)
    write(*,'(A)') '        ): applied the edge null-space polish to Nprof;'
    write(*,'(A)') '        final convergence is evaluated on the polished profile'
    re_eq_finishing = .true.
    converged = .false.
    return
  endif

  ! --- smooth the log-ratio (Nprof is smooth; point features in the measured
  !     ratio are q-evaluation artifacts the update must not chase)
  lr = log(ratio)
  do k = 2, re_eq_n_l - 1
    ratio(k) = exp(0.25d0*lr(k-1) + 0.5d0*lr(k) + 0.25d0*lr(k+1))
  enddo

  ! --- the response-operator update: a damped least-squares solve for the
  !     relative correction to Nprof, using the measured dI(psihat)/dN_k.
  !     Two earlier variants were removed as strictly dominated -- a pointwise
  !     ratio update, which has vanishing gain exactly where the error lives
  !     and leaves a very slow tail, and a cumulative (enclosed-current proxy)
  !     update, which converges but leaves null-space ripple at the beam edge.
  !     Both are described in the .tex if the history is ever needed.
  !     HELD FIXED while the size control is still probing for its Jacobian.
  !
  !     Why: re_eq_lcfs_update measures its Jacobian as df/dx across two
  !     consecutive outer iterations and attributes the whole change in
  !     (LCFS_a, LCFS_kappa) to the actuator. The q transplant runs FIRST each
  !     iteration (equilibrium.f90: re_eq_q_transplant, then re_eq_lcfs_update),
  !     so Nprof moves in between and
  !           df_measured = df_actuator + df_from_the_Nprof_update.
  !     The contamination scales with how fast Nprof is still moving, so the
  !     Jacobian is worst EARLY -- exactly when the size control needs it --
  !     and only becomes accurate once the q channel has settled. Observed
  !     signature: geo_err drifts sideways for most of the run and then
  !     collapses in the last couple of iterations.
  !
  !     Freezing the shape while re_eq_nprobe < n_act makes every measured
  !     column the response to its actuator alone. The gate is on the STATE,
  !     not on a flag set when a probe fires: the iteration that must be frozen
  !     is the one in which the probe is APPLIED, and that happens later in the
  !     SAME iteration (transplant first, then lcfs_update), so a flag set at
  !     the probe would freeze one iteration too late and leave df spanning a
  !     Nprof step after all. n_act is recomputed here from re_eq_lcfs_kappa
  !     exactly as re_eq_lcfs_update does, so no handshake is needed and the
  !     gate is already correct on the very first outer iteration.
  !     Cost: n_act iterations (1-2) in which q does not advance.
  !
  !     Only the SHAPE is frozen. re_eq_rescale_current still pins I_RE, and
  !     rescaling in response to the moved boundary IS part of the actuator
  !     response, not contamination.
  n_act = merge(2, 1, re_eq_lcfs_kappa .gt. 0.d0)
  if (re_eq_size_active .and. (re_eq_nprobe .lt. n_act)) then
    write(*,'(A,I2,A,I2,A)') '        (Nprof shape held: size control probing ', &
      re_eq_nprobe + 1, ' of ', n_act, ')'
  else
    call re_eq_operator_update(node_list, element_list, n_lev, ph_lev, q_lev, c_amp)
    ! confine the updated profile to the beam
    call re_eq_apply_beam_envelope()
  endif



end subroutine re_eq_outer_update


!=======================================================================
!> Re-arm the outer q-matching loop for a NEW equilibrium phase, keeping the
!> Nprof reached so far as the starting profile.
!>
!> Needed when the free-boundary solve is wrapped in its own outer loop: by
!> then the fixed-boundary phase has run to a verdict, so re_eq_done and
!> re_eq_finishing are set and a second loop would exit on its first pass
!> without doing anything. Everything reset here is a judgement about a
!> residual measured against the OLD plasma boundary, and the free-boundary
!> solve moves it:
!>   - the best-iterate records (re_eq_best_err, re_eq_best_err_cur) would
!>     otherwise be compared against errors from a different equilibrium, so
!>     the stagnation counter would fire immediately;
!>   - the Broyden secant pair relates a step in Nprof to a residual change
!>     at the old boundary, which is exactly the correlation that no longer
!>     holds; the memoryless update rebuilds it after one iteration;
!>   - re_eq_best_nprof is deliberately NOT cleared -- re_nprof already holds
!>     the profile this phase starts from, and the record is rewritten as
!>     soon as the first iterate improves on 1.d99.
!> The iteration BUDGET is restarted too, so re_eq_max_it_out means the same
!> thing in each phase rather than being shared between them.
!=======================================================================
!> Stage C: hold the PLASMA SIZE by trimming the radial-position setpoint.
!>
!> Cascade, not a replacement: the existing radial feedback keeps driving
!> ES%R_axis -> R_axis_ref every free-boundary Picard iteration on exactly the
!> metric it always used; this routine only moves that setpoint, once per
!> outer iteration, so that the measured LCFS minor radius reaches
!> re_eq_lcfs_a. Fast loop holds the plasma against the hoop force, slow loop
!> sets how big it is -- separated in TIME, the same disjoint-control property
!> that has made every working configuration here converge.
!>
!> Why the radial setpoint is the size actuator. In a wall-limited plasma the
!> inboard contact is a fixed geometric feature of the vessel, so pushing the
!> plasma inward cannot translate it -- it compresses against the limiter and
!> the whole change appears on the outboard side. Measured on the JET 10 MeV
!> case, for the P4 symmetric circuit (which IS the radial feedback actuator):
!> dR_in = -0.32 mm against dR_out = +18.18 mm. The plasma size and the radial
!> position are therefore the same knob, and no separate shaping actuator is
!> needed. A dedicated coil direction was tried and removed: the best
!> position-neutral combination was ~4x too weak, and the geometric proxy used
!> to choose it (dB_z/dR at the axis) picked the weakest of the eight circuits.
!>
!> This routine does NOT assume that pinning, though. It needs only that
!> dLCFS_a/dR_axis_ref is non-zero and locally monotone, and it MEASURES that
!> by secant rather than assuming a sign or magnitude. Configurations where it
!> does not hold -- a diverted boundary, or an outboard-limited plasma where
!> the response reverses sign -- are reported rather than silently mishandled.
!>
!> Why q amplitude is not the control signal: with the LCFS and I_RE both
!> fixed, q is an OUTPUT, not something to be matched. Confirmed on the two
!> diagnostic runs -- taken to a common LCFS at fixed I_RE, the 100 keV and
!> 10 MeV q amplitudes agree to 0.22%. So the amplitude is a consistency check
!> and the geometry is the constraint. Use re_eq_match_mode = 'q_shape'.
subroutine re_eq_lcfs_update(R_ref, ctl)
  use equil_info, only: ES
  use vacuum,     only: re_eq_coil_amp, pf_coils, n_pf_coils
  implicit none
  real*8, intent(inout) :: R_ref     !< radial position setpoint -> minor radius
  real*8, intent(inout) :: ctl       !< coil amplitude along re_eq_coil_amp -> elongation

  integer :: n, i, ipiv(2), info
  logical :: kap_on
  real*8  :: x(2), f(2), dx(2), df(2), step(2), Jl(2,2), rhs(2), lo(2), hi(2)
  real*8  :: probe(2), scal(2), det, moved
  real*8  :: fn_old, fn_new, fn_pred, den, rho, grow
  logical :: clamped
  real*8, parameter :: TR_GROW = 2.0d0   ! radius factor when the model is good
  real*8, parameter :: TR_SHRK = 0.5d0   !            ... and when it is not
  real*8, parameter :: TR_MIN  = 1.d-2   ! floor, fraction of the actuator scale
  real*8, parameter :: TR_MAX  = 1.0d0   ! ceiling, ditto
  real*8, parameter :: PROBE_F = 2.d-2   ! probe, as a fraction of the actuator scale
  real*8, parameter :: CLAMP_R = 2.5d-1  ! R_axis_ref excursion, fraction of a
  real*8, parameter :: CLAMP_C = 2.0d0   ! ctl excursion, multiples of the base current
  real*8, parameter :: MAXST_F = 5.d-2   ! max step per outer iteration, fraction of scale
  real*8, parameter :: TOL_F   = 0.25d0  ! share of re_eq_tol_q each channel may use
  real*8, parameter :: A_RES   = 1.d-5   ! LCFS_a resolution as reported, 0.01 mm
  real*8, parameter :: K_RES   = 1.d-5   ! LCFS_kappa resolution as reported

  if (re_eq_R_ref_0 .eq. 0.d0) re_eq_R_ref_0 = R_ref
  if (ES%LCFS_a .le. 0.d0) then
    write(*,'(A)') ' WARNING: re_eq: LCFS_a is not positive; the size control cannot run.'
    return
  endif

  kap_on = (re_eq_lcfs_kappa .gt. 0.d0)
  n      = merge(2, 1, kap_on)

  ! --- actuator scales, so every step and clamp below is dimensionless in the
  !     right units on any machine. The kappa actuator is scaled by the largest
  !     base current among the coils it actually drives.
  if (kap_on .and. (re_eq_ctl_ref .eq. 0.d0)) then
    do i = 1, n_pf_coils
      if (abs(re_eq_coil_amp(i)) .gt. 1.d-12) &
        re_eq_ctl_ref = max(re_eq_ctl_ref, abs(pf_coils(i)%current))
    enddo
    if (re_eq_ctl_ref .le. 0.d0) then
      write(*,'(A)') ' ERROR: re_eq: re_eq_lcfs_kappa is set but re_eq_coil_amp is zero on'
      write(*,'(A)') '        every coil carrying current -- the elongation channel has no'
      write(*,'(A)') '        actuator. Generate the direction with'
      write(*,'(A)') '        util/re_equilibrium_prototype/scan_circuit_response.py, which'
      write(*,'(A)') '        reports dkappa/dI per circuit; pick the one with the largest'
      write(*,'(A)') '        |dkappa/da| (it reshapes without resizing).'
      stop 1
    endif
  endif
  scal(1) = re_eq_lcfs_a
  scal(2) = re_eq_ctl_ref

  x(1) = R_ref;  x(2) = ctl
  f(1) = ES%LCFS_a     - re_eq_lcfs_a
  f(2) = 0.d0
  if (kap_on) f(2) = ES%LCFS_kappa - re_eq_lcfs_kappa

  ! --- converged? Relative errors, each held to a quarter of re_eq_tol_q.
  !     q ~ a^2 (1+kappa^2)/2, so both channels feed the q amplitude and both
  !     have to be tight for the amplitude to come out right.
  if ((abs(f(1))/re_eq_lcfs_a .lt. TOL_F*re_eq_tol_q) .and. &
      ((.not. kap_on) .or. (abs(f(2))/re_eq_lcfs_kappa .lt. TOL_F*re_eq_tol_q))) then
    if (kap_on) then
      write(*,'(A,ES10.2,A,ES10.2,A)') ' re_eq: size control satisfied (|a/a_t-1| = ', &
        abs(f(1))/re_eq_lcfs_a, ', |k/k_t-1| = ', abs(f(2))/re_eq_lcfs_kappa, '); frozen'
    else
      write(*,'(A,ES10.2,A)') ' re_eq: size control satisfied (|a/a_t-1| = ', &
        abs(f(1))/re_eq_lcfs_a, '); R_axis_ref frozen'
    endif
    return
  endif

  probe(1:2) = PROBE_F * scal(1:2)
  if (re_eq_trust(1) .le. 0.d0) re_eq_trust(1:2) = MAXST_F * scal(1:2)

  ! --- trust-region update on the step just taken. rho compares the reduction
  !     in |f| that actually happened against the one the Jacobian predicted;
  !     near 1 means the linear model is holding and larger steps are safe.
  if (re_eq_have_pred) then
    fn_old  = sqrt(sum(re_eq_f_prev(1:n)**2))
    fn_new  = sqrt(sum(f(1:n)**2))
    fn_pred = sqrt(sum(re_eq_pred(1:n)**2))
    den     = fn_old - fn_pred
    if (den .gt. 0.d0) then
      rho = (fn_old - fn_new) / den
      if (rho .gt. 0.75d0) then
        grow = TR_GROW
      else if (rho .lt. 0.25d0) then
        grow = TR_SHRK
      else
        grow = 1.d0
      endif
      do i = 1, n
        re_eq_trust(i) = min(max(grow * re_eq_trust(i), TR_MIN * scal(i)), &
                             TR_MAX * scal(i))
      enddo
      if (grow .ne. 1.d0) &
        write(*,'(A,F7.3,A,ES10.3,A,ES10.3)') '        (trust: rho = ', rho, &
          ' -> step limits ', re_eq_trust(1), ' , ', re_eq_trust(2)
    endif
  endif
  re_eq_have_pred = .false.

  ! --- Jacobian: one probe per actuator, then Broyden. Probing one actuator at
  !     a time is what makes the columns separable; a simultaneous step would
  !     leave the two responses inseparable in a single measurement.
  if (re_eq_nprobe .lt. n) then
    if (re_eq_nprobe .ge. 1) then
      ! the previous call probed actuator re_eq_nprobe -- read its column off
      dx = x - re_eq_x_prev
      df = f - re_eq_f_prev
      i  = re_eq_nprobe
      if (abs(dx(i)) .gt. 0.d0) re_eq_J(1:n,i) = df(1:n) / dx(i)
      moved = abs(df(1))
      if (kap_on) moved = max(moved, abs(df(2)) * (A_RES/K_RES))
      if (moved .lt. A_RES) then
        write(*,'(A,I2,A)') ' WARNING: re_eq: actuator ', i, ' moved the LCFS by less than the'
        write(*,'(A)')      '          reported resolution. It has no authority here -- for the'
        write(*,'(A)')      '          radial setpoint that means a diverted or non-contacting'
        write(*,'(A)')      '          boundary; for the coil channel, a re_eq_coil_amp direction'
        write(*,'(A)')      '          that does not reshape. The size control is inactive.'
        return
      endif
    endif
    re_eq_nprobe = re_eq_nprobe + 1
    re_eq_x_prev = x
    re_eq_f_prev = f
    i = re_eq_nprobe
    ! probe toward the target on the channel this actuator mainly drives; the
    ! sign only has to be a guess, the measured column supersedes it at once
    step    = 0.d0
    step(i) = -sign(probe(i), f(min(i,n)))
    goto 100
  endif

  ! --- Broyden update, then a Newton step on the measured Jacobian
  dx = x - re_eq_x_prev
  df = f - re_eq_f_prev
  if (sum(dx(1:n)*dx(1:n)) .gt. 0.d0) &
    re_eq_J(1:n,1:n) = re_eq_J(1:n,1:n) + &
      spread(df(1:n) - matmul(re_eq_J(1:n,1:n), dx(1:n)), 2, n) * &
      spread(dx(1:n), 1, n) / sum(dx(1:n)*dx(1:n))

  det = re_eq_J(1,1)
  if (n .eq. 2) det = re_eq_J(1,1)*re_eq_J(2,2) - re_eq_J(1,2)*re_eq_J(2,1)
  if (abs(det) .le. 0.d0) then
    write(*,'(A)') ' WARNING: re_eq: the size-control Jacobian is singular -- the two'
    write(*,'(A)') '          actuators move the minor radius and the elongation in the same'
    write(*,'(A)') '          proportion, so they cannot be set independently. Pick a'
    write(*,'(A)') '          re_eq_coil_amp direction with a larger |dkappa/da|.'
    return
  endif

  re_eq_x_prev = x
  re_eq_f_prev = f
  Jl(1:n,1:n)  = re_eq_J(1:n,1:n)
  rhs(1:n)     = -f(1:n)
  call dgesv(n, 1, Jl, 2, ipiv, rhs, 2, info)
  if (info .ne. 0) then
    write(*,'(A,I4)') ' WARNING: re_eq: size-control solve failed, info = ', info
    return
  endif
  step(1:n) = rhs(1:n)
  step(n+1:2) = 0.d0

100 continue
  clamped = .false.
  do i = 1, n
    if (abs(step(i)) .gt. re_eq_trust(i)) clamped = .true.
    step(i) = sign(min(abs(step(i)), re_eq_trust(i)), step(i))
  enddo
  ! Only a step that was actually held back by the radius tells us anything
  ! about whether the radius is too small, so only those are worth scoring.
  if ((re_eq_nprobe .ge. n) .and. clamped) then
    re_eq_pred(1:n)  = f(1:n) + matmul(re_eq_J(1:n,1:n), step(1:n))
    re_eq_have_pred  = .true.
  endif
  lo(1) = re_eq_R_ref_0 - CLAMP_R*re_eq_lcfs_a
  hi(1) = re_eq_R_ref_0 + CLAMP_R*re_eq_lcfs_a
  lo(2) = -CLAMP_C*re_eq_ctl_ref
  hi(2) =  CLAMP_C*re_eq_ctl_ref
  do i = 1, n
    x(i) = min(max(x(i) + step(i), lo(i)), hi(i))
  enddo

  if (kap_on) then
    write(*,'(A,F9.5,A,F9.5,A)') ' re_eq: size control: a = ', ES%LCFS_a, &
      ' (target ', re_eq_lcfs_a, ')'
    write(*,'(A,F9.5,A,F9.5,A)') '                      kappa = ', ES%LCFS_kappa, &
      ' (target ', re_eq_lcfs_kappa, ')'
    write(*,'(A,F9.5,A,F9.5,A,ES12.4,A,ES12.4)') '                      R_axis_ref ', &
      R_ref, ' -> ', x(1), ',  coil ctl ', ctl, ' -> ', x(2)
    if ((x(1) .eq. lo(1)) .or. (x(1) .eq. hi(1)) .or. &
        (x(2) .eq. lo(2)) .or. (x(2) .eq. hi(2))) &
      write(*,'(A)') ' WARNING: re_eq: a size-control actuator is against its limit'
  else
    write(*,'(A,F9.5,A,F9.5,A,F9.5,A,F9.5)') ' re_eq: size control: a = ', ES%LCFS_a, &
      ' (target ', re_eq_lcfs_a, ')   R_axis_ref ', R_ref, ' -> ', x(1)
    if ((x(1) .eq. lo(1)) .or. (x(1) .eq. hi(1))) &
      write(*,'(A)') ' WARNING: re_eq: R_axis_ref is against its limit'
  endif

  R_ref = x(1)
  if (kap_on) ctl = x(2)

end subroutine re_eq_lcfs_update


!=======================================================================
!> Banner + column labels for a phase of the convergence log. Written once per
!> phase so the two phases are visually separated and the column set can differ:
!> the geometry error only exists in free boundary, where the LCFS targets are
!> active, and printing an always-blank column in fixed boundary would be
!> misleading.
subroutine re_eq_log_header(phase)
  implicit none
  character(len=*), intent(in) :: phase
  logical :: geo
  ! the geometry channel is requested iff a target LCFS minor radius is set;
  ! the elongation target is optional on top of it
  geo = (trim(phase) .eq. 'free') .and. (re_eq_lcfs_a .gt. 0.d0)
  write(RE_EQ_LOG_UNIT,'(A)') '#'
  if (trim(phase) .eq. 'free') then
    write(RE_EQ_LOG_UNIT,'(A)') '# ===== Start of free boundary iterations ====='
  else
    write(RE_EQ_LOG_UNIT,'(A)') '# ===== Start of fixed boundary iterations ====='
  endif
  if (geo) then
    write(RE_EQ_LOG_UNIT,'(A)') '# outer  #inner   max(q_err)     max(geo_err)   ' // &
      'I_RE[A]        I_RE_in_LCFS[A]  max_edge_fraction'
  else
    write(RE_EQ_LOG_UNIT,'(A)') '# outer  #inner   max(q_err)     ' // &
      'I_RE[A]        I_RE_in_LCFS[A]  max_edge_fraction'
  endif
  call flush_it(RE_EQ_LOG_UNIT)
end subroutine re_eq_log_header


!=======================================================================
!> One data line of the convergence log. Kept in one place because it is
!> written from three sites in re_eq_outer_update (polish revert, finishing
!> verdict, normal iteration) and they must not drift apart.
subroutine re_eq_log_line(n_inner, err, err_siz, siz_active, I_now)
  implicit none
  integer, intent(in) :: n_inner
  real*8,  intent(in) :: err, err_siz, I_now
  logical, intent(in) :: siz_active
  if (siz_active) then
    write(RE_EQ_LOG_UNIT,'(I6,I8,5ES16.6)') re_eq_outer_iter, n_inner, err, err_siz, &
      I_now, re_eq_I_lcfs, maxval(re_cl_edge_frac)
  else
    write(RE_EQ_LOG_UNIT,'(I6,I8,4ES16.6)') re_eq_outer_iter, n_inner, err, &
      I_now, re_eq_I_lcfs, maxval(re_cl_edge_frac)
  endif
  call flush_it(RE_EQ_LOG_UNIT)
end subroutine re_eq_log_line


!=======================================================================
subroutine re_eq_restart_outer()
  implicit none
  re_eq_outer_iter    = 0
  re_eq_best_err      = 1.d99
  re_eq_best_err_cur  = 1.d99
  re_eq_best_err_siz  = 1.d99
  re_eq_n_stall       = 0
  re_eq_have_hist     = .false.
  re_eq_finishing     = .false.
  re_eq_reverted      = .false.
  re_eq_done          = .false.
  re_eq_soft_accepted = .false.
  ! New phase: banner + column labels, so the free-boundary block is visually
  ! separated in the log and can carry the geometry column. Written here rather
  ! than by the caller because this routine is exactly the "new phase" hook and
  ! the two cannot then get out of step.
  call re_eq_log_header('free')

  ! the size Jacobian relates actuator moves to an LCFS measured on the OLD
  ! boundary; keep the actuator VALUES (they are real machine settings) but
  ! drop the stale Jacobian so the next phase re-probes for it
  re_eq_nprobe        = 0
  re_eq_J             = 0.d0
  re_eq_trust         = 0.d0
  re_eq_have_pred     = .false.
end subroutine re_eq_restart_outer


!=======================================================================
!> Apply the beam-edge envelope to the stored Nprof table: the current is
!> confined to labels below re_eq_l_beam with a C1 smoothstep roll-off of
!> width re_eq_l_beam_width, leaving a current-free (vacuum) annulus
!> between the beam edge and the wall. Applied to the TABLE itself so that
!> the GS source, the current integral, the output file and the marker
!> loader all inherit it consistently. Must be re-applied after every
!> operation that modifies Nprof (transplant update, smoothing): the
!> cumulative transplant and the polish would otherwise regenerate
!> current beyond the beam edge.
subroutine re_eq_apply_beam_envelope()
  ! table hygiene only: zero the RAW table strictly beyond the beam edge
  ! (where the edge factor vanishes anyway) so that the cumulative
  ! transplant carries no phantom current there. Idempotent by
  ! construction -- the smoothstep envelope itself is applied at
  ! EVALUATION time (re_eq_edge_factor), never to the table.
  implicit none
  integer :: k
  ! Absorbing edge: the last confined drift surface carries no density. This
  ! is the one place every profile-modifying path (transplant, edge polish,
  ! initial guess) passes through, so enforcing it here covers them all.
  ! In the cumulative transplant this is a post-hoc zero of the last table
  ! point: the update is explicit and pointwise, so the NEIGHBOURS do not
  ! adapt and the profile meets zero across one table interval rather than
  ! rolling off. Prototype (hollow 10 MeV): the jump at the beam edge falls
  ! from 0.94 to 0.28 of the profile peak. A true roll-off needs the
  ! constraint imposed inside a solve, i.e. the response-operator update.
  if (re_eq_absorbing_edge) re_nprof(re_eq_n_l) = 0.d0
  if (re_eq_l_beam .ge. 1.d0) return
  do k = 1, re_eq_n_l
    if (re_nprof_l(k) .gt. re_eq_l_beam) re_nprof(k) = 0.d0
  enddo
end subroutine re_eq_apply_beam_envelope


!=======================================================================
!> Plasma minor-radius scale [m] for the solver's internal length scales
!> (cylindrical initial Nprof guess, drift-axis fit radius, find_RZ retry
!> offsets, printed d_s): re_eq_lcfs_a when set, otherwise amin. amin is the
!> scale of the computational DOMAIN boundary -- with an R_Z_psi_bnd_file it
!> multiplies the file contour and is then 1 for a domain taken as written,
!> typically the vessel -- so it is the plasma radius only for an analytic
!> boundary that coincides with the plasma edge.
function re_eq_a_scale() result(a)
  use phys_module, only: amin
  implicit none
  real*8 :: a
  if (re_eq_lcfs_a .gt. 0.d0) then
    a = re_eq_lcfs_a
  else
    a = amin
  endif
end function re_eq_a_scale


!=======================================================================
!> Roughness of the Nprof table: sqrt( int (n'')^2 dl ) with
!> n = Nprof/max(Nprof), over the same rows the re_eq_smooth_len penalty
!> acts on. Reported every outer iteration so the q-error / smoothness
!> trade-off of a given re_eq_smooth_len is visible.
function re_eq_nprof_roughness() result(rough)
  implicit none
  real*8  :: rough, n_ref, dl
  integer :: k
  rough = 0.d0
  n_ref = maxval(re_nprof(1:re_eq_n_l))
  if (n_ref .le. 0.d0) return
  dl = re_nprof_l(2) - re_nprof_l(1)
  do k = 2, re_eq_n_l - 1
    if ((re_eq_l_beam .lt. 1.d0) .and. (re_nprof_l(k+1) .gt. re_eq_l_beam)) cycle
    rough = rough + ((re_nprof(k-1) - 2.d0*re_nprof(k) + re_nprof(k+1)) / n_ref / dl**2)**2
  enddo
  rough = sqrt(rough * dl)
end function re_eq_nprof_roughness


!=======================================================================
!> Remove the null-space ripple of Nprof: blended [1/4,1/2,1/4] smoothing,
!> full strength towards l = 1, off below l = 0.5. Near the controllability
!> edge of the transplant, short-wavelength structure in Nprof is nearly
!> invisible to q (the flux-surface average smears it), so iteration noise
!> accumulates there without feedback; it is physically insignificant but
!> imprints oscillations on the edge current density.
subroutine re_eq_smooth_nprof()
  implicit none
  integer :: k, ipass, n_pass
  real*8  :: Ns(re_eq_n_l), wb, w_lo, w_wd
  ! In vacuum-annulus mode (l_beam < 1) the polish is much stronger: the
  ! accumulated null-space structure at the beam edge has wavelengths of
  ! order 0.1 in the label (a bump-dip pair pinned at the control clamp),
  ! and the envelope re-imposes the physical edge shape after smoothing
  ! anyway. In wall-limited mode the milder validated setting is kept,
  ! since Nprof near l = 1 carries real edge current.
  if (re_eq_l_beam .ge. 1.d0) then
    n_pass = 6;   w_lo = 0.5d0;  w_wd = 0.3d0
  else
    ! 50 passes ~ smoothing width 0.05 in the label, matched to the
    ! lambda ~ 0.1 null-space undulation at the beam edge
    n_pass = 50;  w_lo = 0.45d0; w_wd = 0.25d0
  endif
  do ipass = 1, n_pass
    Ns = re_nprof(1:re_eq_n_l)
    do k = 2, re_eq_n_l - 1
      Ns(k) = 0.25d0*re_nprof(k-1) + 0.5d0*re_nprof(k) + 0.25d0*re_nprof(k+1)
    enddo
    do k = 1, re_eq_n_l
      wb = min(max((re_nprof_l(k) - w_lo)/w_wd, 0.d0), 1.d0)
      re_nprof(k) = (1.d0 - wb)*re_nprof(k) + wb*Ns(k)
    enddo
  enddo
  call re_eq_apply_beam_envelope()
end subroutine re_eq_smooth_nprof


!=======================================================================
!> Piecewise-linear interpolation of the q profile in psihat.
function re_eq_interp_q(n, ph, q, x) result(qval)
  implicit none
  integer, intent(in) :: n
  real*8,  intent(in) :: ph(n), q(n), x
  real*8              :: qval, xx
  integer             :: k
  xx = min(max(x, ph(1)), ph(n))
  do k = 2, n
    if (xx .le. ph(k)) exit
  enddo
  k = min(k, n)
  qval = q(k-1) + (q(k) - q(k-1)) * (xx - ph(k-1)) / (ph(k) - ph(k-1))
end function re_eq_interp_q


!=======================================================================
!> Write the per-class data, the Nprof table and a summary to
!> re_equilibrium.dat: everything the kinetic marker initializer needs to
!> sample the stationary density n_s ~ w_s Nprof(Ahat_s)/R. Plain text with
!> a versioned header (kept easily extensible; the reader lives in
!> particles/initialisers/mod_re_equilibrium_init.f90 and must be kept in sync).
subroutine re_eq_write_output(my_id, node_list, element_list, bnd_node_list)
  use constants, only: MASS_ELECTRON, SPEED_OF_LIGHT, EL_CHG
  use data_structure
  use equil_info, only: ES
  implicit none
  integer,                    intent(in) :: my_id
  type (type_node_list),      intent(in) :: node_list
  type (type_element_list),   intent(in) :: element_list
  type (type_bnd_node_list),  intent(in) :: bnd_node_list
  integer :: iunit, s, k, ifail
  ! --- alpha table for continuous marker sampling (see below)
  integer, parameter :: N_ATAB = 65
  real*8  :: a_tab(N_ATAB), Aax_tab(N_ATAB), Aed_tab(N_ATAB)
  real*8  :: alpha_max, alpha_k, R_ax, Z_ax, A_ax
  logical :: want_atab

  ! ================================================================
  ! alpha table: A_axis(alpha) and A_edge(alpha) on a UNIFORM grid
  ! spanning both signs of alpha.
  !
  ! The marker loader needs these at each MARKER's alpha = xi p / e, not
  ! at the quadrature-class values. Markers span a wider range than the
  ! classes: a marker in the wide-pitch tail has |xi| << |<xi>|, hence
  ! alpha -> 0 (and, in the broad-pitch cases, alpha of the OPPOSITE
  ! sign). The class table cannot serve that -- it is log-spaced in
  ! |alpha| with no node anywhere near 0.
  !
  ! A uniform grid over [-alpha_max, +alpha_max] is the right choice
  ! because A_axis(alpha) ~ -psi_axis + alpha R_axis is near-LINEAR in
  ! alpha, and because alpha = 0 must be represented exactly: there the
  ! drift surface degenerates to a flux surface and the normalized label
  ! reduces to psihat, with no singularity.
  !
  ! alpha_max = p_max/e is a hard bound: |alpha| = |xi| p / e <= p / e.
  ! ================================================================
  want_atab = (trim(re_eq_dist_format) .ne. 'ekin_xi_w')
  if (want_atab) then
    alpha_max = 0.d0
    do s = 1, re_eq_n_class
      ! p/e for this class, i.e. |alpha| at |xi| = 1
      alpha_max = max(alpha_max, abs(re_cl_alpha(s) / re_cl_xi(s)))
    enddo
    alpha_max = 1.02d0 * alpha_max            ! small margin
    do k = 1, N_ATAB
      alpha_k = -alpha_max + 2.d0*alpha_max*dble(k-1)/dble(N_ATAB-1)
      a_tab(k) = alpha_k
      call re_eq_find_drift_axis(node_list, element_list, alpha_k, &
                                 ES%R_axis, ES%Z_axis, R_ax, Z_ax, A_ax, ifail)
      if (ifail .ne. 0) then
        ! should not happen (alpha = 0 is the flux-surface limit and the
        ! magnetic axis is always an extremum of A = -psi), but do not let
        ! a table point abort a converged equilibrium: fall back to the
        ! analytic small-drift form.
        A_ax = alpha_k * ES%R_axis - ES%psi_axis
      endif
      ! + re_eq_psi_shift: both are computed from the grid, which in the
      ! free-boundary path has NOT yet been shifted by psi_offset_freeb,
      ! while the class table already has been. A = alpha R - psi, so
      ! psi -> psi - offset maps A -> A + offset exactly. Zero for fixed
      ! boundary. Without this the whole marker population is displaced
      ! radially by offset/(A_edge - A_axis) in label.
      Aax_tab(k) = A_ax + re_eq_psi_shift
      Aed_tab(k) = re_eq_A_edge_bnd(alpha_k, node_list, bnd_node_list) &
                   + re_eq_psi_shift
    enddo
  endif

  iunit = 439
  open(iunit, file='re_equilibrium.dat', action='write', status='replace')
  write(iunit,'(A)') '# JOREK kinetic RE drift-surface equilibrium, format version 2'
  write(iunit,'(A)') '# A_s/e = alpha_s * R - psi;  Ahat_s = (A_s/e - A_axis)/(A_edge - A_axis)'
  write(iunit,'(A)') '# n_s(R,Z) = w_s * Nprof(Ahat_s) / R  [m^-3]; psi in the units of the restart file'
  write(iunit,'(A,I6)')     'n_class ', re_eq_n_class
  write(iunit,'(A,I6)')     'n_l     ', re_eq_n_l
  write(iunit,'(A,ES23.15)') 'I_RE    ', re_eq_I_now
  write(iunit,'(A,ES23.15)') 'q_err   ', re_eq_q_err
  write(iunit,'(A,ES23.15)') 'psi_bnd ', re_eq_psi_bnd
  ! ES is not refreshed after the free-boundary psi shift, so put it in the
  ! final frame explicitly (psi -> psi - offset). Zero for fixed boundary.
  write(iunit,'(A,ES23.15)') 'psi_axis', ES%psi_axis - re_eq_psi_shift
  write(iunit,'(A,ES23.15)') 'taper   ', re_eq_edge_taper
  write(iunit,'(A,ES23.15)') 'l_beam  ', re_eq_l_beam
  write(iunit,'(A,ES23.15)') 'l_beam_w', re_eq_l_beam_width
  ! --- continuous-distribution descriptor: lets the marker loader rebuild
  !     the SAME f(p,xi) the equilibrium integrated, rather than being
  !     limited to the quadrature nodes.
  write(iunit,'(A,A)')       'dist_fmt ', trim(re_eq_dist_format)
  write(iunit,'(A,I6)')     'n_alpha ', re_eq_n_alpha
  write(iunit,'(A,ES23.15)') 'av_zeff ', re_eq_av_zeff
  write(iunit,'(A,ES23.15)') 'av_ztot ', re_eq_av_ztot
  write(iunit,'(A,ES23.15)') 'av_eec  ', re_eq_av_e_over_ec
  write(iunit,'(A,ES23.15)') 'av_lnl  ', re_eq_av_lnlambda
  write(iunit,'(A,I6)')     'n_atab  ', merge(N_ATAB, 0, want_atab)
  write(iunit,'(A,ES23.15)') 'R_edge  ', re_eq_R_edge
  write(iunit,'(A)') '# classes: s  E_kin[eV]  xi  weight  gamma  v_par[m/s]  alpha[Wb/m]  A_axis[Wb]  A_edge[Wb]  R_axis[m]  Z_axis[m]  edge_fraction'
  do s = 1, re_eq_n_class
    write(iunit,'(I5,11ES23.15)') s, re_cl_ekin(s), re_cl_xi(s), re_cl_w(s),   &
      re_cl_gamma(s), re_cl_vpar(s), re_cl_alpha(s), re_cl_A_axis(s),          &
      re_cl_A_edge(s), re_cl_R_axis(s), re_cl_Z_axis(s), re_cl_edge_frac(s)
  enddo

  ! --- achieved vs target q on the evaluation levels. Written unconditionally
  !     (this routine runs before re_eq_finalize), so a run that gave up still
  !     leaves enough to localize the residual in psihat_n.
  if (re_eq_n_qlast .gt. 0) then
    open(iunit+1, file='re_qprofile.dat', action='write', status='replace')
    write(iunit+1,'(A)') '# psihat_n    q_achieved    q_target    q/q_t - 1'
    do k = 1, re_eq_n_qlast
      write(iunit+1,'(4ES23.15)') re_eq_ph_last(k), re_eq_q_last(k), &
        re_eq_qt_eval(re_eq_ph_last(k)), &
        re_eq_q_last(k)/re_eq_qt_eval(re_eq_ph_last(k)) - 1.d0
    enddo
    close(iunit+1)
  endif
  write(iunit,'(A)') '# nprof: l  Nprof(l) [m^-2]'
  do k = 1, re_eq_n_l
    write(iunit,'(2ES23.15)') re_nprof_l(k), re_nprof(k)
  enddo

  ! --- alpha table, for continuous marker sampling only
  if (want_atab) then
    write(iunit,'(A)') '# alpha table: alpha[Wb/m]  A_axis[Wb]  A_edge[Wb]'
    do k = 1, N_ATAB
      write(iunit,'(3ES23.15)') a_tab(k), Aax_tab(k), Aed_tab(k)
    enddo
  endif
  close(iunit)

  write(*,*) ' re_eq: wrote re_equilibrium.dat (per-class data + Nprof table)'

end subroutine re_eq_write_output


!=======================================================================
!> Close the convergence log (call at the end of the equilibrium phase).
subroutine re_eq_finalize(converged)
  implicit none
  logical, intent(in) :: converged
  close(RE_EQ_LOG_UNIT)
  if (.not. converged) then
    write(*,*) 'ERROR: re_eq: q-profile matching did NOT converge: max|q/q_t-1| = ', re_eq_q_err
    write(*,*) '       The residual history is in re_eq_convergence.log.'
    stop 1
  endif
end subroutine re_eq_finalize

end module mod_re_kinetic_equilibrium
