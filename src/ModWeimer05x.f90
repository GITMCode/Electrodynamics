!  Weimer05x: Weimer (2005) W05sc extended past the edge of its data, for
!  extreme solar-wind driving. w05x_solve turns one set of inputs into the
!  inputs W05 runs at, the boundary and the amplitude ratio; w05x_setmodel
!  sets W05 up with that boundary.
!
!  Inside Weimer limits (B_t <= BEdge, V <= VEdge, pressure <= D_c) this is W05
!  driven by the total pressure D_p + |B|^2/2mu0. Past the limit:
!   - W05 is run at the edge inputs (B scaled as a vector to BEdge, so the
!     clock angle is kept; V capped at VEdge; pressure capped at D_c);
!   - the boundary follows magnetopause compression mapped down a dipole,
!       sin^2(b - 4.2) = sin^2(b_0 + k5 D_c - 4.2) (D_total/D_c)^(1/6.6),
!     clamped at 4.2 + acos(1/sqrt(2*6.6)) = 78.22 deg colatitude;
!   - the potential is scaled by an amplitude ratio (selectable):
!       none       : 1 (W05 at the edge, the floor)
!       hillsiscoe : Hill-Siscoe with E held at the edge value, so only the
!                    pressure grows (Siscoe et al. 2002), Sigma_P = 15 S
!       ridley     : Ridley (2005) eq. 9 reconnection term, actual inputs
!                    over edge inputs (B, V and n free)
!
!  D_c is where the compression law's slope equals W05's k5, so the
!  boundary and its slope are continuous there.

module ModWeimer05x

  implicit none

  private

  public :: w05x_solve
  public :: w05x_setmodel
  public :: w05x_edge
  public :: w05x_dcrit
  public :: w05x_bndy
  public :: w05x_bndy_max
  public :: w05x_ratio_hillsiscoe
  public :: w05x_ratio_ridley

  integer, parameter, public :: iW05xAmpNone_ = 0
  integer, parameter, public :: iW05xAmpHillSiscoe_ = 1
  integer, parameter, public :: iW05xAmpRidley_ = 2

  ! W05's own dynamic-pressure constant (setmodel/setboundary), nPa per cm^-3 (km/s)^2:
  real, parameter, public :: w05xPressureConst = 1.6726e-6
  ! Offset of W05's boundary pole toward midnight (xc in setboundary), deg:
  real, parameter, public :: w05xPoleOffset = 4.2
  ! Magnetopause standoff r ~ D^(-1/gamma) (Shue et al. 1997):
  real, parameter, public :: w05xGamma = 6.6
  ! Pedersen conductance in the Hill-Siscoe ratio, S:
  real, parameter, public :: w05xSigmaP = 15.0

  real, parameter :: pi = 3.14159265358979323846
  real, parameter :: deg2rad = pi/180.0
  real, parameter :: rad2deg = 180.0/pi
  real, parameter :: mu0 = 4.0e-7*pi
  real, parameter :: massProton = 1.6726e-27
  ! Magnetic pressure per nT^2, in nPa: 1e-18 T^2 / (2 mu0) Pa = 1e-9/(2 mu0) nPa
  real, parameter, public :: w05xMagPressureConst = 1.0e-9/(2.0*mu0)

contains

  !-------------------------------------------------------------------------
  ! Weimer05x for one set of inputs (nT, km/s, cm^-3, nT^2): the inputs W05
  ! runs at (byE, bzE, vE, nE), the boundary (deg) and the amplitude ratio.
  ! W05's boundary has no tilt term and is even in By, so these serve both
  ! hemispheres. Leaves W05 set up at zero tilt and zero density, so call
  ! w05x_setmodel before epotval.
  ! iError: 0 ok; 1 n or b2 < 0. The inputs are assumed finite: GITM's IMF
  ! reader drops rows that are not.
  subroutine w05x_solve(by, bz, v, n, b2, bEdge, vEdge, iAmp, &
                        byE, bzE, vE, nE, bndy, ratio, isClamped, iError)
    use w05sc, only: setmodel, bndyfitr
    use ModW05_read_data, only: bndya

    real, intent(in) :: by, bz, v, n, b2, bEdge, vEdge
    integer, intent(in) :: iAmp
    real, intent(out) :: byE, bzE, vE, nE, bndy, ratio
    logical, intent(out) :: isClamped
    integer, intent(out) :: iError
    real :: bt, btE, k5, b0, dc, dP, pM, dTot, pE, eEdge, clockF

    byE = by
    bzE = bz
    vE = v
    nE = n
    bndy = 0.0
    ratio = 1.0
    isClamped = .false.
    iError = 0

    if (n < 0.0 .or. b2 < 0.0) then
      iError = 1
      return
    endif

    ! Edge of W05's data, and the pressures (nPa):
    call w05x_edge(by, bz, v, bEdge, vEdge, byE, bzE, btE, vE)
    dP = w05xPressureConst*n*v**2
    pM = w05xMagPressureConst*b2
    dTot = dP + pM

    ! W05's own boundary at the edge, with its pressure term zeroed:
    call setmodel(byE, bzE, 0.0, vE, 0.0, 'epot')
    b0 = bndyfitr
    k5 = bndya(6)
    dc = w05x_dcrit(b0, k5)
    bndy = w05x_bndy(b0, k5, dc, dTot, isClamped)

    ! W05 runs at the edge pressure pE. Inside the edge W05 gets its inputs
    ! unchanged (nE = n); otherwise n is set so that C nE vE^2 = pE.
    pE = min(dP, dc)
    if (v <= vEdge .and. dP <= dc) then
      nE = n
    else
      nE = pE/(w05xPressureConst*vE**2)
    endif

    bt = sqrt(by**2 + bz**2)
    select case (iAmp)
    case (iW05xAmpHillSiscoe_)
      eEdge = 1.0e-3*vE*btE
      clockF = 0.0
      if (bt > 0.0) clockF = sin(0.5*atan2(by, bz))**2
      ratio = w05x_ratio_hillsiscoe(dTot, dc, eEdge, clockF)
    case (iW05xAmpRidley_)
      ratio = w05x_ratio_ridley(bt, v, n, btE, vE, nE)
    case default
      ratio = 1.0
    end select

  end subroutine w05x_solve

  !-------------------------------------------------------------------------
  ! W05's setmodel, then its boundary replaced by Weimer05x's. epotval reads
  ! the boundary from w05sc's bndyfitr, which setmodel overwrites, so this
  ! replaces every setmodel call in the Weimer05x grid loop.
  subroutine w05x_setmodel(by, bz, tilt, v, n, bndy)
    use w05sc, only: setmodel, bndyfitr
    real, intent(in) :: by, bz, tilt, v, n, bndy
    call setmodel(by, bz, tilt, v, n, 'epot')
    bndyfitr = bndy
  end subroutine w05x_setmodel

  !-------------------------------------------------------------------------
  ! Largest boundary the compression law can map: the dipole field line
  ! from the 1/gamma law's inflection, plus the pole offset. 78.2236 deg.
  real function w05x_bndy_max()
    w05x_bndy_max = w05xPoleOffset + acos(1.0/sqrt(2.0*w05xGamma))*rad2deg
  end function w05x_bndy_max

  !-------------------------------------------------------------------------
  ! Edge inputs: B_t scaled as a vector to at most bEdge, V capped at vEdge.
  subroutine w05x_edge(by, bz, v, bEdge, vEdge, byE, bzE, btE, vE)
    real, intent(in) :: by, bz, v, bEdge, vEdge
    real, intent(out) :: byE, bzE, btE, vE
    real :: bt, s

    bt = sqrt(by**2 + bz**2)
    s = 1.0
    if (bt > bEdge) s = bEdge/bt
    byE = s*by
    bzE = s*bz
    btE = s*bt
    vE = min(v, vEdge)

  end subroutine w05x_edge

  !-------------------------------------------------------------------------
  ! Handoff pressure D_c (nPa) for a pressure-free W05 boundary b0 (deg) and
  ! W05's pressure coefficient k5 (deg/nPa). D_c solves
  !   tan(lambda) = 2 gamma k5_rad D,   lambda = b0 + k5 D - 4.2 deg,
  ! the point where the compression law's slope equals k5. The function
  ! f(D) = tan(lambda) - 2 gamma k5_rad D is strictly decreasing on
  ! [0, D_m], with D_m where the boundary reaches w05x_bndy_max. If f has no
  ! root there, the law stays linear: D_c = huge.
  real function w05x_dcrit(b0, k5)
    real, intent(in) :: b0, k5
    real :: bMax, dMax, k5Rad, lo, hi, mid, fMid
    integer :: iIter

    w05x_dcrit = huge(1.0)
    bMax = w05x_bndy_max()
    if (k5 <= 0.0 .or. b0 <= w05xPoleOffset .or. b0 >= bMax) return

    k5Rad = k5*deg2rad
    dMax = (bMax - b0)/k5
    if (f(dMax) >= 0.0) return

    lo = 0.0
    hi = dMax
    do iIter = 1, 100
      mid = 0.5*(lo + hi)
      fMid = f(mid)
      if (fMid > 0.0) then
        lo = mid
      else
        hi = mid
      endif
      if (hi - lo <= 1.0e-10*dMax) exit
    enddo
    w05x_dcrit = hi

  contains

    real function f(d)
      real, intent(in) :: d
      f = tan((b0 + k5*d - w05xPoleOffset)*deg2rad) - 2.0*w05xGamma*k5Rad*d
    end function f

  end function w05x_dcrit

  !-------------------------------------------------------------------------
  ! Boundary (deg colatitude about the offset pole) for total pressure dTot.
  ! Linear in pressure (W05's own k5) up to dc, compression law past it,
  ! then clamped at w05x_bndy_max (isClamped says whether the clamp bit).
  real function w05x_bndy(b0, k5, dc, dTot, isClamped)
    real, intent(in) :: b0, k5, dc, dTot
    logical, intent(out) :: isClamped
    real :: s2, bMax

    if (dTot <= dc) then
      w05x_bndy = b0 + k5*dTot
    else
      s2 = sin((b0 + k5*dc - w05xPoleOffset)*deg2rad)**2*(dTot/dc)**(1.0/w05xGamma)
      w05x_bndy = w05xPoleOffset + asin(sqrt(min(s2, 1.0)))*rad2deg
    endif

    bMax = w05x_bndy_max()
    isClamped = (w05x_bndy > bMax)
    if (isClamped) w05x_bndy = bMax

  end function w05x_bndy

  !-------------------------------------------------------------------------
  ! Pressure-only Hill-Siscoe ratio Phi_HS(E_e, dTot)/Phi_HS(E_e, dc):
  !   (dTot/dc)^(1/3) (sqrt(dc) + a)/(sqrt(dTot) + a),
  !   a = 0.0125 xi Sigma_P E_e F,   xi = 4.45 - 1.08 log10(Sigma_P),
  ! with eEdge = V_e B_t,e / 1000 (mV/m) and clockF = sin^2(theta/2).
  ! Exactly 1 at or below dc (taken, not computed: 0/0 at dTot = 0).
  real function w05x_ratio_hillsiscoe(dTot, dc, eEdge, clockF)
    real, intent(in) :: dTot, dc, eEdge, clockF
    real :: xi, a

    w05x_ratio_hillsiscoe = 1.0
    if (dTot <= dc) return

    xi = 4.45 - 1.08*log10(w05xSigmaP)
    a = 0.0125*xi*w05xSigmaP*eEdge*clockF
    w05x_ratio_hillsiscoe = (dTot/dc)**(1.0/3.0)*(sqrt(dc) + a)/(sqrt(dTot) + a)

  end function w05x_ratio_hillsiscoe

  !-------------------------------------------------------------------------
  ! Ridley (2005) eq. 9 reconnection-term ratio, actual over edge inputs:
  !   B_t (1 - exp(-M_A/3)) r_ms, with r_ms ~ P_sw^(-1/6),
  ! P_sw = C n V^2 + B_t^2/2mu0 and M_A = V sqrt(mu0 n m_p)/B_t. The clock
  ! angle factor sin^3(theta/2), 11.7/9 and Ridley's B_s cancel. 1 when
  ! either term is zero (B_t = 0 or n = 0).
  real function w05x_ratio_ridley(bt, v, n, btE, vE, nE)
    real, intent(in) :: bt, v, n, btE, vE, nE
    real :: termActual, termEdge

    w05x_ratio_ridley = 1.0
    termActual = recon_term(bt, v, n)
    termEdge = recon_term(btE, vE, nE)
    if (termActual > 0.0 .and. termEdge > 0.0) &
      w05x_ratio_ridley = termActual/termEdge

  contains

    real function recon_term(b, vel, den)
      real, intent(in) :: b, vel, den
      real :: machA, pSw
      recon_term = 0.0
      if (b <= 0.0 .or. den <= 0.0) return
      machA = vel*1.0e3*sqrt(mu0*den*1.0e6*massProton)/(b*1.0e-9)
      pSw = w05xPressureConst*den*vel**2 + w05xMagPressureConst*b**2
      recon_term = b*(1.0 - exp(-machA/3.0))*pSw**(-1.0/6.0)
    end function recon_term

  end function w05x_ratio_ridley

end module ModWeimer05x
