    ! This module contains Fortran 90 adaptations mostly of
    ! routines from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling
    ! and Brian P. Flannery
    !
    ! This routines do one-dimensional and multidimensional
    ! minimization.  For the most part, these routines do
    ! unconstrained minimization.
    !
    ! GOLDEN1       golden section search (easier version)
    !               1d minimization given bounds
    !               does not use derivatives
    !
    ! GOLDEN        golden section search
    !               1d minimization given bounds
    !               does not use derivatives
    !
    ! BRENT1        brent algorithm (easier version)
    !               1d minimization given bounds
    !               does not use derivatives
    !
    ! BRENT         brent algorithm
    !               1d minimization given bounds
    !               does not use derivatives
    !
    ! DBRENT1       brent algorithm with derivatives (easy version)
    !               1d minimization given bounds
    !               need to supply derivative
    !
    ! DBRENT        brent algorithm with derivatives
    !               1d minimization given bounds
    !               need to supply derivative
    !
    ! AMOEBA1       Nelder Mead (easy version)
    !               multidimensional minimization
    !               algorithm does not use derivatives
    !
    ! AMOEBA        Nelder Mead
    !               multidimensional minimization
    !               algorithm does not use derivatives
    !
    ! AMOEBA_BC1    Nelder Mead
    !               multidimensional minimization
    !               algorithm does not use derivatives
    !               adapted to handle exclusive bound constraints
    !               using a transformation
    !
    ! AMOEBA_BC2    Nelder Mead
    !               multidimensional minimization
    !               algorithm does not use derivatives
    !               adapted to handle inclusive bound constraints
    !               using a transformation
    !
    ! AMOEBA_BC3    Nelder Mead
    !               multidimensional minimization
    !               algorithm does not use derivatives
    !               adapted to handle bound constraints
    !               using a penalty function
    !
    ! POWELL1       Powell (easy version)
    !               multidimensional minimization
    !               algorithm does not use derivatives in any way
    !               This is a direct set method which makes use
    !               of a sub-algorithm utilizing 1d minimization (Brent)
    !
    ! POWELL        Powell
    !               multidimensional minimization
    !               algorithm does not use derivatives in any way
    !               This is a direct set method which makes use
    !               of a sub-algorithm utilizing 1d minimization (Brent)
    !
    ! FRPRMN1       Polak-Ribiere minimization (easier to use)
    !               multidimensional minimization
    !               user must supply gradient
    !               This is a direction set method which makes use
    !               of a sub-aglorithm utilizing 1d minimization (Brent)
    !
    ! FRPRMN        Polak-Ribiere minimization
    !               multidimensional minimization
    !               user must supply gradient
    !               This is a direction set method which makes use
    !               of a sub-aglorithm utilizing 1d minimization (Brent)
    !
    ! DFPMIN1       BFGS variant of DFP minimization (easy version)
    !               multidimensional minimization
    !               user must supply gradient
    !
    ! DFPMIN        BFGS variant of DFP minimization
    !               multidimensional minimization
    !               user must supply gradient
    !
    ! Adapted into Fortran 90 by Patrick Macnamara
    ! https://sites.google.com/site/pmacnama/

    module min_tools
    use function_types
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: golden1, golden, brent1, brent, dbrent1, dbrent
    public :: amoeba2, amoeba1, amoeba
    public :: amoeba_bc1, amoeba_bc2, amoeba_bc3, amoeba_bc4
    public :: powell1, powell, frprmn1, frprmn, dfpmin1, dfpmin

    real(dp), private, parameter :: pi_const = 4.0_dp*atan2(1.0_dp,1.0_dp)

    type min_interval
        real(dp) :: a, x, b
        real(dp) :: fa, fx, fb
    end type min_interval

    ! used with linmin routine
    type, extends(functor) :: linmin_functor
        integer :: n                ! number of dimensions
        real(dp), dimension(:), pointer :: p  ! point
        real(dp), dimension(:), pointer :: d  ! direction
        class(multi_functor), pointer :: mvfunc ! multi-variate function
    contains
    procedure :: evaluate => linmin_functor_evaluate
    end type linmin_functor

    !************************************************************


    ! extend functor class, use for transformation (exclusive)
    type, extends(multi_functor) :: functor_wrapper1
        class(multi_functor), pointer :: func
        real(dp), dimension(:), pointer :: lb, ub
    contains
    procedure :: evaluate => function_wrap1
    procedure :: transform_inputs => transform_inputs1
    procedure :: untransform_inputs => untransform_inputs1
    end type functor_wrapper1

    ! extend functor class, use for transformation (inclusive)
    type, extends(multi_functor) :: functor_wrapper2
        class(multi_functor), pointer :: func
        real(dp), dimension(:), pointer :: lb, ub
    contains
    procedure :: evaluate => function_wrap2
    procedure :: transform_inputs => transform_inputs2
    procedure :: untransform_inputs => untransform_inputs2
    end type functor_wrapper2

    !************************************************************

    contains

    !************************************************************
    ! HELPER FUNCTIONS
    !************************************************************

    !**************************************************************************
    ! function vfi_functor_evaluate (member of vfi_functor class)
    !**************************************************************************
    ! exlusive transformation
    function function_wrap1(obj, x)

    class(functor_wrapper1), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp) :: function_wrap1

    real(dp), dimension(size(x,dim=1)) :: x_utr ! untransformed

    ! transform inputs
    call obj%untransform_inputs(x, x_utr)

    ! evaluate the function at x given the parameters stored in obj
    function_wrap1 = obj%func%evaluate(x_utr)

    end function function_wrap1

    !**************************************************************************
    ! subroutine transform_inputs1
    !**************************************************************************
    ! exclusive transformation, do not include end points
    subroutine transform_inputs1(obj, x, xtr)
    class(functor_wrapper1), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(out) :: xtr

    !xtr = -(1.0_dp/a) * log( (xu - x) / (x - xl) )
    xtr = -log( (obj%ub - x) / (x - obj%lb) )

    end subroutine transform_inputs1

    !**************************************************************************
    ! subroutine untransform_inputs1
    !**************************************************************************
    ! exclusive transformation, do not include end points
    subroutine untransform_inputs1(obj, xtr, x)
    class(functor_wrapper1), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: xtr
    real(dp), dimension(:), intent(out) :: x

    !x = xl + (xu - xl) / (1 + exp(-a*xtr))
    x = obj%lb + (obj%ub - obj%lb) / (1.0_dp + exp(-xtr))

    end subroutine untransform_inputs1

    !**************************************************************************
    ! function vfi_functor_evaluate (member of vfi_functor class)
    !**************************************************************************
    ! exlusive transformation
    function function_wrap2(obj, x)

    class(functor_wrapper2), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp) :: function_wrap2

    real(dp), dimension(size(x,dim=1)) :: x_utr ! untransformed

    ! transform inputs
    call obj%untransform_inputs(x, x_utr)

    ! evaluate the function at x given the parameters stored in obj
    function_wrap2 = obj%func%evaluate(x_utr)

    end function function_wrap2

    !**************************************************************************
    ! subroutine transform_inputs2
    !**************************************************************************
    ! exclusive transformation, do not include end points
    subroutine transform_inputs2(obj, x, xtr)
    class(functor_wrapper2), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(out) :: xtr

    integer :: i, n
    real(dp) :: xx

    n = size(x, dim=1)

    do i = 1,n
        xx = 2.0_dp*(x(i) - obj%lb(i))/(obj%ub(i)-obj%lb(i)) - 1.0_dp
        ! shift by 2*pi to avoid problems at zero in fminsearch
        ! otherwise, the initial simplex is vanishingly small
        xtr(i) = 2.0_dp*pi_const + asin( max( -1.0_dp, min(1.0_dp, xx) ) )
    end do

    end subroutine transform_inputs2

    !**************************************************************************
    ! subroutine untransform_inputs2
    !**************************************************************************
    ! exclusive transformation, do not include end points
    subroutine untransform_inputs2(obj, xtr, x)
    class(functor_wrapper2), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: xtr
    real(dp), dimension(:), intent(out) :: x

    !x = xl + (xu - xl) / (1 + exp(-a*xtr))
    !x = obj%lb + (obj%ub - obj%lb) / (1.0_dp + exp(-xtr))
    integer :: i, n
    real(dp) :: zz

    n = size(x, dim=1)

    do i = 1,n
        zz = 0.5_dp*( sin(xtr(i)) + 1.0_dp )
        x(i) = obj%lb(i) + (obj%ub(i) - obj%lb(i))*zz
    end do

    end subroutine untransform_inputs2

    !**************************************************************************
    ! function satisfies_bounds
    !**************************************************************************
    function satisfies_bounds(x, lb, ub)
    real(dp), dimension(:), intent(in) :: x, lb, ub
    logical :: satisfies_bounds

    integer :: i, n

    n = size(x, dim=1)

    ! check whether x satisfies bounds
    satisfies_bounds = .true.
    i = 1
    do while ( satisfies_bounds .and. i <= n )
        if ( x(i) < lb(i) .or. x(i) > ub(i) ) then
            satisfies_bounds = .false.
        end if
        i = i + 1
    end do

    end function satisfies_bounds

    !**************************************************************************
    ! function mnbrak1
    !**************************************************************************
    ! Searches the interval [a, b] for 3 points [a, x, b] such that
    ! f(a) > f(x) < f(b).  This assumes that the interval [a,b] actually
    ! contains a minimum.
    function mnbrak1(func, x_low, x_high, nfev) result(interval)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x_low, x_high
    integer, intent(out) :: nfev

    type(min_interval) :: interval ! output

    ! parameters
    real(dp), parameter :: W1 = 0.3819660112501051_dp  ! (3-sqrt(5))/2
    real(dp), parameter :: W2 = 0.6180339887498949_dp  ! 1-(3-sqrt(5))/2
    real(dp), parameter :: EPSABS = 1.0e-12_dp
    real(dp), parameter :: EPSREL = 1.0e-6_dp
    integer, parameter :: MAX_ITER = 100

    ! local variables
    real(dp) :: a, b, x, fa, fb, fx
    logical :: min_est_f, exception
    integer :: iter

    ! get inputs
    a = x_low
    b = x_high
    x = W1 * a + W2 * b

    fa = func%evaluate(a)
    fb = func%evaluate(b)
    fx = func%evaluate(x)
    nfev = 3

    min_est_f = (fx < fa .and. fx < fb)
    exception = .false.

    iter = 0
    do while ( .not. min_est_f .and. .not. exception )
        ! at this point
        ! fx >= fa or fx >= fb
        ! assume interval is valid
        ! if fa == fb, then fx < fa or fx < fb

        ! throw away worst estimate
        if (fa > fb) then
            a  = x
            fa = fx
        else
            ! must be the case that fb > fa here
            b  = x
            fb = fx
        end if

        ! find new guess for x
        x  = W1 * a + W2 * b
        fx = func%evaluate(x)
        nfev = nfev + 1

        ! stop if valid interval found
        if (fx < fa .and. fx < fb) then
            min_est_f = .true.
        end if

        ! also stop if the interval has converged
        if ( abs(b-a) <= EPSABS + EPSREL * min(abs(a), abs(b)) ) then
            exception = .true.
        end if

        ! also stop if maximum iterations reached
        iter = iter + 1
        if (iter >= MAX_ITER) then
            exception = .true.
        end if

    end do

    ! save results
    interval%x  = x
    interval%a  = a
    interval%b  = b
    interval%fx = fx
    interval%fa = fa
    interval%fb = fb

    end function mnbrak1

    !**************************************************************************
    ! function mnbrak2
    !**************************************************************************
    ! Searches the interval [a, b] for 3 points [a, x, b] such that
    ! f(a) > f(x) < f(b), without actually evaluating the function at the endpoints.
    ! This assumes that the interval [a,b] actually contains a minimum.
    function mnbrak2(func, x_low, x_high, nfev) result(interval)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x_low, x_high
    integer, intent(out) :: nfev

    type(min_interval) :: interval ! output

    ! parameters
    real(dp), parameter :: EPSABS = 1.0e-12_dp
    real(dp), parameter :: EPSREL = 1.0e-6_dp
    integer, parameter :: MAX_ITER = 100

    ! local variables
    real(dp) :: a, b, x, fa, fb, fx, a0, b0
    logical :: min_est_f, exception
    integer :: iter

    ! copy inputs
    a0 = x_low; b0 = x_high

    ! divide interval equally
    a = a0 + 0.25_dp * (b0 - a0)
    b = a0 + 0.75_dp * (b0 - a0)
    x = a0 + 0.50_dp * (b0 - a0)

    fa = func%evaluate(a)
    fb = func%evaluate(b)
    fx = func%evaluate(x)
    nfev = 3

    min_est_f = (fx < fa .and. fx < fb)
    exception = .false.

    iter = 0
    do while ( .not. min_est_f .and. .not. exception )
        ! at this point, fx >= fa or fx >= fb
        ! assume interval is valid
        ! if fa == fb, then fx < fa and fx < fb

        ! throw away worst estimate
        if (fa > fb) then
            ! throw out a
            ! x is the new lower bound
            a  = x
            fa = fx
            a0 = x

            ! the old b becomes the middle point
            x  = b
            fx = fb

            ! add additional point to the right of b
            b  = 0.5_dp*(b + b0)
            fb = func%evaluate(b)
            nfev = nfev + 1
        else
            ! must be the case that fb > fa here

            ! throw out b
            ! x is the new upper bound
            b  = x
            fb = fx
            b0 = x

            ! the old a becomes the middle point
            x  = a
            fx = fa

            ! test new a the left of a
            a  = 0.5_dp*(a0 + a)
            fa = func%evaluate(a)
            nfev = nfev + 1
        end if

        ! stop if valid interval found
        if (fx < fa .and. fx < fb) then
            min_est_f = .true.
        end if

        ! also stop if the interval has converged
        if ( abs(b-a) <= EPSABS + EPSREL * min(abs(a), abs(b)) ) then
            exception = .true.
        end if

        ! also stop if maximum iterations reached
        iter = iter + 1
        if (iter >= MAX_ITER) then
            exception = .true.
        end if

    end do

    ! save results
    interval%x  = x
    interval%a  = a
    interval%b  = b
    interval%fx = fx
    interval%fa = fa
    interval%fb = fb

    end function mnbrak2

    !**************************************************************************
    ! subroutine mnbrak
    !**************************************************************************
    ! Given a function func, and given distinct initial points ax and bx,
    ! this routine searches in the downhill direction (defined by the function
    ! as evaluated at the initial points) and returns new points ax, bx, cx
    ! that bracket a minimum of the function.  Also returned are the function
    ! values at the three points, fa, fb, fc.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    !
    ! This routine assumes func(x) can be evaluated for any x
    function mnbrak(func, x_low, x_high, nfev) result(ivl)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x_low, x_high
    integer, intent(out) :: nfev    ! number of function calls

    type(min_interval) :: ivl ! output

    real(dp), parameter :: GOLD = 1.618034_dp
    real(dp), parameter :: GLIMIT = 100.0_dp
    real(dp), parameter :: TINY = 1.0e-20_dp

    real(dp) :: ax, bx, cx, fa, fb, fc
    real(dp) :: dum, fu, q, r, u, ulim

    ! save inputs
    ax = x_low
    bx = x_high

    ! evaluate functions at inputs ax and bx
    fa = func%evaluate(ax)
    fb = func%evaluate(bx)
    nfev = 2

    if (fb > fa) then
        ! switch roles of a and b so that we can go downhill
        ! in the direction from a to b
        dum = ax
        ax  = bx
        bx  = dum
        dum = fb
        fb  = fa
        fa  = dum
    end if

    cx = bx + GOLD*(bx-ax)  ! first guess for c
    fc = func%evaluate(cx)           ! evaluate function at c
    nfev = nfev + 1

    ! at this point fb <= fa
    ! as long as f(x) is well behaved, it should be the case that fb < fa
    ! if this condition below fails, fb < fc, and we've found a
    ! [a, b, c] such that f(b) < f(a) and f(b) < f(c)
    do while ( fb >= fc )
        ! compute u by parabolic extrapolation from a,b,c
        ! TINY is used to prevent any possible division by zero
        r = (bx-ax)*(fb-fc)
        q = (bx-cx)*(fb-fa)
        u = bx-((bx-cx)*q-(bx-ax)*r)/(2.0_dp*sign(max(abs(q-r),TINY),q-r))
        ulim = bx+GLIMIT*(cx-bx)  ! we won't go farther than this
        if ( (bx-u)*(u-cx) > 0.0_dp) then
            ! parabolic u is between b and c
            fu = func%evaluate(u)
            nfev = nfev + 1
            if (fu < fc) then
                ! got a minimum between b and c
                ax = bx
                fa = fb
                bx = u
                fb = fu

                ivl = construct_interval(ax, bx, cx, fa, fb, fc);
                return
            else if (fu > fb) then
                ! got a minimum between a and u
                cx = u
                fc = fu

                ivl = construct_interval(ax, bx, cx, fa, fb, fc);
                return
            end if

            ! parabolic fit was no use
            ! use default magnification
            u  = cx+GOLD*(cx-bx)
            fu = func%evaluate(u)
            nfev = nfev + 1

        else if ((cx-u)*(u-ulim) > 0.0_dp) then
            ! parabolic fit is between c and its allowed limit
            fu = func%evaluate(u)
            nfev = nfev + 1
            if (fu < fc) then
                bx = cx
                cx = u
                u  = cx+GOLD*(cx-bx)
                fb = fc
                fc = fu
                fu = func%evaluate(u)
                nfev = nfev + 1
            end if
        else if ((u-ulim)*(ulim-cx) >= 0.0_dp) then
            ! limit parabolic u to maximum allowed value
            u  = ulim
            fu = func%evaluate(u)
            nfev = nfev + 1
        else
            ! reject parabolic u, use default magnification
            u  = cx+GOLD*(cx-bx)
            fu = func%evaluate(u)
            nfev = nfev + 1
        end if

        ! eliminate oldest point and continue
        ax = bx
        bx = cx
        cx = u
        fa = fb
        fb = fc
        fc = fu
    end do

    ivl = construct_interval(ax, bx, cx, fa, fb, fc);
    return

    end function mnbrak

    !**************************************************************************
    ! function construct_interval
    !**************************************************************************
    function construct_interval(a, b, c, fa, fb, fc) result(ivl)
    real(dp), intent(in) :: a, b, c, fa, fb, fc
    type(min_interval) :: ivl ! output

    if (a < c) then
        ivl%a  = a;  ivl%x  = b;  ivl%b  = c;
        ivl%fa = fa; ivl%fx = fb; ivl%fb = fc;
    else
        ivl%a  = c;  ivl%x  = b;  ivl%b  = a;
        ivl%fa = fc; ivl%fx = fb; ivl%fb = fa;
    end if

    end function construct_interval

    !************************************************************
    ! MAIN MINIMIZATION ROUTINES
    !************************************************************

    !**************************************************************************
    ! function golden1
    !**************************************************************************
    ! This uses the golden section search algorithm to find a minimum known
    ! to exist in the interval [x1, x2].  The minimum is returned as xmin,
    ! and the minimized function value is returned.
    function golden1(func, x1, x2, tol, xmin, nfev) result(fval)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x1, x2, tol
    real(dp), intent(out) :: xmin
    integer, intent(out) :: nfev

    real(dp) :: fval ! output

    ! local variables
    integer :: nfev0
    type(min_interval) :: ivl

    ! first find bracketing triplet
    ! avoids evaluating function at boundary
    ivl = mnbrak2(func, x1, x2, nfev0)
    nfev = nfev0

    ! now use golden section search algorithm to find minimum
    fval = golden(func, ivl%a, ivl%x, ivl%b, tol, xmin, nfev0)
    nfev = nfev + nfev0

    end function golden1

    !**************************************************************************
    ! function golden
    !**************************************************************************
    ! Given a function f, and given a bracketing triplet of abscissas ax,bc, cx
    ! (such that bx is between ax and cs, and f(bx) is less than both f(ax)
    ! and f(cx)), this routine performs a golden section search for the minimum
    ! isolating it to a fractional precision of about tol.  The abscissae of the
    ! minimum is returned as xmin, and the minimum function value is returned as
    ! fval, the returned function value.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function golden(func, ax, bx, cx, tol, xmin, nfev) result(fval)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: ax, bx, cx, tol
    real(dp), intent(out) :: xmin
    integer, intent(out) :: nfev

    real(dp) :: fval ! output

    ! the golden ratios
    real(dp), parameter :: R = 0.618033988749895_dp
    real(dp), parameter :: C = 1.0_dp-R

    ! local variables
    real(dp) :: f1, f2, x0, x1, x2, x3

    x0 = ax ! at any given time, we keep track of four points: x0, x1, x2, x3
    x3 = cx
    if (abs(cx-bx) > abs(bx-ax)) then
        ! make x0 to x1 the smaller segment
        ! and fill in the new point to be tried
        x1 = bx
        x2 = bx+C*(cx-bx)
    else
        x2 = bx
        x1 = bx-C*(bx-ax)
    end if

    ! the initial function evaluations
    ! note that we never need to evaluate the function
    ! at the original endpoints
    f1 = func%evaluate(x1)
    f2 = func%evaluate(x2)
    nfev = 2

    do while ( abs(x3-x0) > tol*(abs(x1)+abs(x2)) )
        if (f2 < f1) then
            x0 = x1
            x1 = x2
            x2 = R*x1+C*x3
            f1 = f2
            f2 = func%evaluate(x2)
            nfev = nfev + 1
        else
            x3 = x2
            x2 = x1
            x1 = R*x2+C*x0
            f2 = f1
            f1 = func%evaluate(x1)
            nfev = nfev + 1
        end if

        ! don't check for whether nfev >= NFEVMAX
        ! algorithm is guaranteed to converge
    end do

    ! we are done
    ! return the best of the two current values
    if (f1 < f2) then
        fval   = f1
        xmin   = x1
    else
        fval   = f2
        xmin   = x2
    end if

    return

    end function golden

    !**************************************************************************
    ! function brent1
    !**************************************************************************
    ! This uses the Brent algorithm to find a minimum known
    ! to exist in the interval [x1, x2].  The minimum is returned as xmin,
    ! and the minimized function value is returned as brent1.
    function brent1(func, x1, x2, tol, maxfun, xmin, eflag, nfev) result(fval)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x1, x2, tol
    integer, intent(in) :: maxfun
    real(dp), intent(out) :: xmin
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval

    real(dp), parameter :: W1 = 0.3819660112501051_dp  ! (3-sqrt(5))/2

    ! local variables
    real(dp) :: x

    ! don't think we need to find the bracketing triplet
    ! this is the initial point chosen by Matlab's fminbnd
    x = x1 + W1 * (x2 - x1)

    ! set maximum number of function evaluations
    !maxfun = 500

    ! use brent algorithm to find minimum
    fval = brent(func, x1, x, x2, tol, maxfun, xmin, eflag, nfev)

    end function brent1

    !**************************************************************************
    ! function brent
    !**************************************************************************
    ! Given a function f, and given a bracketing triplet of abscissas ax, bx, cx
    ! (such that bx is between ax and cx, and f(bx) is less than both
    ! f(ax) and f(cx)), this routine isolates the minimum to a fractional
    ! precision of about tol using Brent's method.  The abscissa of
    ! the minimum is returned as xmin, and the minimum function value is
    ! returned as brent, the returned function value.
    !
    ! Modified termination condition to be same as fminbnd in Matlab.
    ! where tol is equivalent to TolX in Matlab.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function brent(func, ax, bx, cx, tol, maxfun, xmin, eflag, nfev) result(fval)
    !real(dp), external :: func
    !interface
    !  function func(x)
    !    import :: dp
    !    real(dp), intent(in) :: x
    !    real(dp) :: func
    !  end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: ax, bx, cx, tol
    integer, intent(in) :: maxfun
    real(dp), intent(out) :: xmin
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    ! parameters
    real(dp), parameter :: CGOLD = 0.381966011250105_dp
    !real(dp), parameter :: ZEPS  = 1.0e-10_dp
    !integer, parameter :: ITMAX = 500
    !integer, parameter :: FEVMAX = 500

    ! local variables
    real(dp) :: a,b,d,e,etemp,fu,fv,fw,fx,p,q,r,tol1,tol2,u,v,w,x,xm
    real(dp) :: seps
    integer :: iter
    logical :: use_golden

    seps = SQRT( EPSILON(bx) )

    iter = 0
    eflag = -1

    ! a and b must be in ascending order, although the input
    ! abscissas need not be
    a = min(ax,cx)
    b = max(ax,cx)

    ! initializations:
    v = bx
    w = v
    x = v
    e = 0.0_dp  ! this will be the distance moved on the step before last
    fx = func%evaluate(x)
    fv = fx
    fw = fx
    nfev = 1

    ! test for convergence for initial point:
    xm = 0.5_dp*(a+b)
    !tol1 = tol*abs(x)+ZEPS
    tol1 = seps*abs(x) + tol / 3.0_dp
    tol2 = 2.0_dp*tol1
    if (abs(x-xm) <= (tol2-0.5_dp*(b-a))) then
        eflag = 1
    end if

    do while(eflag < 0)

        iter = iter + 1

        use_golden = .true.
        if (abs(e) > tol1) then
            ! construct a trial parabolic fit
            r = (x-w)*(fx-fv)
            q = (x-v)*(fx-fw)
            p = (x-v)*q-(x-w)*r
            q = 2.0_dp*(q-r)

            if (q > 0.0_dp) then
                p = -p
            end if
            q = abs(q)
            etemp = e
            e = d

            ! determine acceptability of the parabolic fit
            if (abs(p)>=abs(0.5_dp*q*etemp) .or. p<=q*(a-x) .or. p >= q*(b-x)) then
                ! the parabolic fit is not okay, use golden section step
                use_golden = .true.
            else
                ! parabolic fit is okay
                d = p/q
                u = x+d
                if (u-a < tol2 .or. b-u < tol2) then
                    d = sign(tol1,xm-x)
                end if

                ! skip over the golden section step
                use_golden = .false.
            end if

        end if

        if (use_golden) then
            ! we arrive here for the golden section step
            ! which we take into the larger of the two segments
            if (x >= xm) then
                e = a-x
            else
                e = b-x
            end if

            ! take the golden section step
            d = CGOLD*e
        end if

        ! arrive here with d computed either from parabolic fit
        ! or from golden section
        if (abs(d) >= tol1) then
            u = x + d
        else
            u = x + sign(tol1,d)
        end if

        ! evaluate function at u
        ! this is the one function evaluation per iteration
        fu = func%evaluate(u)
        nfev = nfev + 1

        ! now decided what to do with this function evaluation
        if (fu <= fx) then
            if (u >= x) then
                a = x
            else
                b = x
            end if
            v  = w
            fv = fw
            w  = x
            fw = fx
            x  = u
            fx = fu
        else
            if (u < x) then
                a = u
            else
                b = u
            end if
            if (fu <= fw .or. w == x) then
                v  = w
                fv = fw
                w  = u
                fw = fu
            else if (fu <= fv .or. v == x .or. v == w) then
                v  = u
                fv = fu
            end if
        end if

        ! test for convergence
        xm = 0.5_dp*(a+b)
        !tol1 = tol*abs(x)+ZEPS
        tol1 = seps*abs(x) + tol/3.0_dp
        tol2 = 2.0_dp*tol1
        if (abs(x-xm) <= (tol2-0.5_dp*(b-a))) then
            eflag = 1
        else if (nfev >= maxfun) then
            eflag = 0
        end if
        !else if (iter >= ITMAX .or. nfev >= FEVMAX) then
        !    eflag = 0
        !end if

    end do

    ! save solution
    xmin = x
    fval = fx

    end function brent

    !**************************************************************************
    ! function dbrent1
    !**************************************************************************
    ! This uses the Brent algorithm (with derivatives) to find a minimum known
    ! to exist in the interval [x1, x2].  The minimum is returned as xmin,
    ! and the minimized function value is returned as dbrent1.
    real(dp) function dbrent1(func, x1, x2, tol, maxiter, xmin, eflag, nfev, ndev)
    class(functor_fdf), intent(in) :: func
    real(dp), intent(in) :: x1, x2, tol
    integer, intent(in) :: maxiter
    real(dp), intent(out) :: xmin
    integer, intent(out) :: eflag, nfev, ndev

    real(dp), parameter :: W1 = 0.3819660112501051_dp  ! (3-sqrt(5))/2

    ! local variables
    real(dp) :: x

    ! don't think we need to find the bracketing triplet
    ! this is the initial point chosen by Matlab's fminbnd
    x = x1 + W1 * (x2 - x1)

    ! set maximum number of iterations
    !maxiter = 200 ! default option

    ! now use Brent algorithm to find minimum
    dbrent1 = dbrent(func, x1, x, x2, tol, maxiter, xmin, eflag, nfev, ndev)

    end function dbrent1

    !**************************************************************************
    ! function dbrent
    !**************************************************************************
    ! Given a function f and its derivative function df , and given a bracketing
    ! triplet of abscissas ax , bx , cx [such that bx is between ax and cx , and
    ! f(bx) is less than both f(ax) and f(cx) ], this routine isolates the minimum
    ! to a fractional precision of about tol using a modification of Brent�s method
    ! that uses derivatives. The abscissa of the minimum is returned as xmin,
    ! and the minimum function value is returned as dbrent , the returned
    ! function value.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    real(dp) function dbrent(func, ax, bx, cx, tol, maxiter, xmin, eflag, nfev, ndev)
    !real(dp), external :: f, df
    class(functor_fdf), intent(in) :: func
    real(dp), intent(in) :: ax, bx, cx, tol
    real(dp), intent(out) :: xmin
    integer, intent(in) :: maxiter
    integer, intent(out) :: eflag, nfev, ndev

    !integer, parameter :: ITMAX = 200
    real(dp), parameter :: ZEPS = 1.0e-10_dp

    real(dp) :: a, b, d, d1, d2, du, dv, dw, dx, e
    real(dp) :: fu, fv, fw, fx, olde, tol1, tol2, u1, u2
    real(dp) :: u, v, w, x, xm
    logical :: ok1, ok2, use_golden
    integer :: iter

    iter = 0
    eflag = -1

    a = min(ax,cx)
    b = max(ax,cx)
    v = bx
    w = v
    x = v
    e = 0.0_dp

    fx = func%evaluate(x)
    fv = fx
    fw = fx
    dx = func%evaluate_deriv(x)
    dv = dx
    dw = dx
    nfev = 1
    ndev = 1

    ! test for convergence before starting
    xm = 0.5_dp*(a+b)
    tol1 = tol*abs(x)+ZEPS
    tol2 = 2.0_dp*tol1
    if (abs(x-xm) <= (tol2-0.5_dp*(b-a))) then
        eflag = 1
    end if

    do while(eflag < 0)

        iter = iter + 1

        use_golden = .true.
        if (abs(e) > tol1) then
            ! initialize these ds to an out-of-bracket value
            d1 = 2.0_dp*(b-a)
            d2 = d1
            if (dw /= dx) then
                d1 = (w-x)*dx/(dx-dw)   ! secant method with one point
            end if
            if (dv /= dx) then
                d2 = (v-x)*dx/(dx-dv)   ! and the other
            end if

            ! which of these two estimates should we take?  We will insist
            ! that they be within the bracket, and on the side pointed to
            ! by the derivative at x
            u1 = x + d1
            u2 = x + d2
            ok1 = ((a-u1)*(u1-b) > 0.0_dp) .and. (dx*d1 <= 0.0_dp)
            ok2 = ((a-u2)*(u2-b) > 0.0_dp) .and. (dx*d2 <= 0.0_dp)
            olde = e
            e = d

            ! take only an acceptable d
            if (.not. (ok1 .or. ok2)) then
                ! neither d is acceptable
                use_golden = .true.
            else
                ! either d1 or d2 is acceptable (maybe both)
                if (ok1 .and. ok2) then
                    ! if both are acceptable, take the smallest one
                    if (abs(d1) < abs(d2)) then
                        d = d1
                    else
                        d = d2
                    end if
                else if (ok1) then
                    d = d1  ! only d1 is acceptable, take this
                else
                    d = d2  ! only d2 is acceptable, take this
                end if

                if (abs(d) > abs(0.5_dp*olde)) then
                    ! use golden section step instead
                    use_golden = .true.
                else
                    ! accept this parabolic step
                    u = x + d
                    if (u-a < tol2 .or. b-u < tol2) then
                        d = sign(tol1,xm-x)
                    end if
                    !goto 2
                    use_golden = .false.
                end if

            end if

        end if

        if (use_golden) then
            ! decide which segment by the sign of the derivative
            if ( dx >= 0.0_dp ) then
                e = a - x
            else
                e = b - x
            end if
            d = 0.5_dp*e   ! bisection, not golden section
        end if

        if (abs(d) >= tol1) then
            u  = x + d
            fu = func%evaluate(u)
            nfev = nfev + 1
        else
            u  = x + sign(tol1,d)
            fu = func%evaluate(u)
            nfev = nfev + 1
            if (fu > fx) then
                ! if the minimum step in the downhill direction takes us uphill
                ! then we are done
                eflag = 2
            end if
        end if

        if (eflag /= 2) then
            ! all the housekeeping:
            du = func%evaluate_deriv(u)
            ndev = ndev + 1
            if (fu <= fx) then
                if (u >= x) then
                    a = x
                else
                    b = x
                end if
                v  = w
                fv = fw
                dv = dw
                w  = x
                fw = fx
                dw = dx
                x  = u
                fx = fu
                dx = du
            else
                if (u < x) then
                    a = u
                else
                    b = u
                end if
                if (fu <= fw .or. w == x) then
                    v  = w
                    fv = fw
                    dv = dw
                    w  = u
                    fw = fu
                    dw = du
                else if (fu <= fv .or. v == x .or. v == w) then
                    v  = u
                    fv = fu
                    dv = du
                end if
            end if

            ! test for convergence
            xm = 0.5_dp*(a+b)
            tol1 = tol*abs(x)+ZEPS
            tol2 = 2.0_dp*tol1
            if (abs(x-xm) <= (tol2-0.5_dp*(b-a))) then
                eflag = 1
            else if (iter >= maxiter) then
                eflag = 0
            end if
        end if

    end do

    xmin   = x
    dbrent = fx

    end function dbrent

    !**************************************************************************
    ! function amoeba1
    !**************************************************************************
    ! easier to use version
    function amoeba1(func, ndim, x, xtol, ftol, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim) :: x       ! input and output
    real(dp), intent(in) :: xtol, ftol
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    integer :: maxfun

    ! use default from Matlab's fminsearch
    !maxiter = 200*size(x)
    maxfun = 200*size(x)

    fval = amoeba(func, ndim, x, xtol, ftol, maxfun, eflag, nfev)

    end function amoeba1

    !**************************************************************************
    ! function amoeba
    !**************************************************************************
    ! Multidimensional minimization of the function func(x) where x(1:ndim) is
    ! a vector in ndim dimensions, by the downhill simplex method of
    ! Nelder and Mead. The matrix p(1:ndim+1,1:ndim) is input. Its ndim+1 rows
    ! are ndim -dimensional vectors which are the vertices of the starting simplex.
    ! Also input is the vector y(1:ndim+1) , whose components must be
    ! pre-initialized to the values of func evaluated at the ndim+1 vertices (rows)
    ! of p ; and ftol the fractional convergence tolerance to be achieved in the
    ! function value (n.b.!). On output, p and y will have been reset to ndim+1
    ! new points all within ftol of a minimum function value, and iter gives
    ! the number of function evaluations taken.
    !
    ! Modifed to take x(1:ndim) as an initial guess for solution.  Algorithm
    ! then computes initial simplex.
    !
    ! Outputs:
    ! eflag:
    !   eflag = 1 if algorithm successfully converges
    !   eflag = 0 if maximum number of iterations reached
    !
    ! nfev: number of function evaluations
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function amoeba(func, ndim, x, xtol, ftol, maxfun, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim) :: x       ! input and output
    real(dp), intent(in) :: xtol, ftol
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    real(dp), dimension(ndim) :: lb, ub
    integer :: i

    ! set lb, ub to -HUGE,HUGE
    do i = 1,ndim
        lb(i) = -HUGE(0.0_dp)
        ub(i) = +HUGE(0.0_dp)
    end do

    fval = amoeba_bc3(func, ndim, x, lb, ub, xtol, ftol, maxfun, eflag, nfev)

    end function amoeba

    !**************************************************************************
    ! function amoeba2
    !**************************************************************************
    function amoeba2(func, ndim, x, p, y, xtol, ftol, maxfun, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim) :: x       ! input and output
    real(dp), dimension(ndim,ndim+1), intent(inout) :: p   ! simplex points
    real(dp), dimension(ndim+1), intent(inout) :: y        ! values of points on simplex
    real(dp), intent(in) :: xtol, ftol
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    real(dp), dimension(ndim) :: lb, ub
    integer :: i

    ! set lb, ub to -HUGE,HUGE
    do i = 1,ndim
        lb(i) = -HUGE(0.0_dp)
        ub(i) = +HUGE(0.0_dp)
    end do

    fval = amoeba_bc4(func, ndim, x, lb, ub, p, y, xtol, ftol, maxfun, eflag, nfev)

    end function amoeba2

    !**************************************************************************
    ! function amoeba_bc1
    !**************************************************************************
    ! Adds exclusive bound constraints, using transformation
    function amoeba_bc1(func, ndim, x, lb, ub, xtol, ftol, maxfun, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), target, intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim) :: x       ! input and output
    real(dp), dimension(ndim), target, intent(in) :: lb, ub
    real(dp), intent(in) :: xtol, ftol
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    integer :: i
    real(dp), dimension(ndim) :: xtr
    type(functor_wrapper1) :: func_wrp

    ! set function wrapper object
    func_wrp%func => func
    func_wrp%lb => lb
    func_wrp%ub => ub

    ! check whether input x satisfies the bounds at each point
    do i = 1,ndim
        if ( x(i) <= lb(i) ) then
            x(i) = lb(i) + 0.001_dp*(ub(i)-lb(i))
        else if ( x(i) >= ub(i) ) then
            x(i) = ub(i) - 0.001_dp*(ub(i)-lb(i))
        end if
    end do

    ! check whether ub(i) > lb(i)
    if ( any( lb >= ub ) ) then
        eflag = -2
        nfev = 0
        fval = 0.0_dp
    else
        ! transform input
        !call min_transform_inputs(x, lb, ub, xtr)
        call func_wrp%transform_inputs(x, xtr)

        ! call nelder mead, using transformed function
        fval = amoeba(func_wrp, ndim, xtr, xtol, ftol, maxfun, eflag, nfev)

        ! untransform inputs
        !call min_untransform_inputs(xtr, lb, ub, x)
        call func_wrp%untransform_inputs(xtr, x)
    end if

    end function amoeba_bc1

    !**************************************************************************
    ! function amoeba_bc2
    !**************************************************************************
    ! Adds inclusive bound constraints, using transformation
    function amoeba_bc2(func, ndim, x, lb, ub, xtol, ftol, maxfun, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), target, intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim) :: x       ! input and output
    real(dp), dimension(ndim), target, intent(in) :: lb, ub
    real(dp), intent(in) :: xtol, ftol
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    integer :: i
    real(dp), dimension(ndim) :: xtr
    type(functor_wrapper2) :: func_wrp

    ! set function wrapper object
    func_wrp%func => func
    func_wrp%lb => lb
    func_wrp%ub => ub

    ! check whether input x satisfies the bounds at each point
    do i = 1,ndim
        if ( x(i) < lb(i) ) then
            x(i) = lb(i)
        else if ( x(i) > ub(i) ) then
            x(i) = ub(i)
        end if
    end do

    ! check whether ub(i) > lb(i)
    if ( any( lb >= ub ) ) then
        eflag = -2
        nfev = 0
        fval = 0.0_dp
    else
        ! transform input
        !call min_transform_inputs(x, lb, ub, xtr)
        call func_wrp%transform_inputs(x, xtr)

        ! call nelder mead, using transformed function
        fval = amoeba(func_wrp, ndim, xtr, xtol, ftol, maxfun, eflag, nfev)

        ! untransform inputs
        !call min_untransform_inputs(xtr, lb, ub, x)
        call func_wrp%untransform_inputs(xtr, x)
    end if

    end function amoeba_bc2

    !**************************************************************************
    ! function amoeba_bc3
    !**************************************************************************
    ! Nelder Mead, adapted to handle bound constraints via penalty
    function amoeba_bc3(func, ndim, x, lb, ub, xtol, ftol, maxfun, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim),intent(inout) :: x
    real(dp), dimension(ndim), intent(in) :: lb, ub
    real(dp), intent(in) :: xtol, ftol
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    ! local arrays
    real(dp), dimension(ndim,ndim+1) :: p
    real(dp), dimension(ndim+1) :: y

    ! initialize simplex
    call init_simplex(func, ndim, x, lb, ub, p, y)

    ! main Nelder Mead algorithm
    fval = amoeba_bc4(func, ndim, x, lb, ub, p, y, xtol, ftol, maxfun, eflag, nfev)

    end function amoeba_bc3

    !**************************************************************************
    ! function amoeba_bc4
    !**************************************************************************
    ! Nelder Mead, with simplex already intialized
    ! Bound constraints implemented via penalty
    function amoeba_bc4(func, ndim, x, lb, ub, p, y, xtol, ftol, maxfun, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim),intent(inout) :: x
    real(dp), dimension(ndim), intent(in) :: lb, ub
    real(dp), dimension(ndim,ndim+1), intent(inout) :: p   ! simplex points
    real(dp), dimension(ndim+1), intent(inout) :: y        ! values of points on simplex
    real(dp), intent(in) :: xtol, ftol
    integer, intent(in) :: maxfun
    integer, intent(inout) :: eflag, nfev

    real(dp) :: fval ! output

    ! local arrays
    real(dp), dimension(ndim) :: psum

    ! local variables
    real(dp) :: ysave, ytry, fac, dist_x
    !real(dp) :: swap
    integer :: iter, i, ihi, ilo, inhi, j
    logical :: recompute_psum, converged, conv_x, conv_f

    iter = 0
    nfev = ndim+1 ! ndim+1 function evaluations by init_simplex
    eflag = -1
    recompute_psum = .true.

    do while (eflag < 0)

        iter = iter + 1

        ! enter here when starting or have just overall contracted
        ! re-compute psum
        if (recompute_psum) then
            psum = SUM( p, dim=2 )
        end if

        ! enter here when have just changed a single point
        ! determine which point is the 
        ! highest (worst), next-highest, and lowest (best)
        ilo = 1
        if (y(1) > y(2)) then
            ihi  = 1; inhi = 2;
        else
            ihi  = 2; inhi = 1;
        end if

        ! loop over the points of the simplex
        ! to update ilo, inhi, ihi
        do i = 1,ndim+1
            ! update lowest (best) [ilo]
            if (y(i) <= y(ilo)) then
                ilo = i
            end if

            ! update next-highest and highest (worst) [inhi, ihi]
            if (y(i) > y(ihi)) then
                inhi = ihi
                ihi  = i
            else if (y(i) > y(inhi)) then
                if (i /= ihi) then
                    inhi = i
                end if
            end if
        end do

        ! compute the fractional range from highest to lowest and return if satisfactory
        !rtol = 2.0*abs(y(ihi) - y(ilo))/(abs(y(ihi)) + abs(y(ilo)))
        !rtol = 2.0*abs(y(ihi) - y(ilo))/(abs(y(ihi)) + abs(y(ilo))+TINY)
        !converged = rtol < ftol
        ! might need to re-think convergence criterion
        !converged = 2.0_dp*abs(y(ihi) - y(ilo)) <= ftol *(abs(y(ihi)) + abs(y(ilo)))

        ! use convergence criterion in Matlab's fminsearch
        ! stop when
        ! (a) maximum coordinate difference between current best point and other points in
        !     the simplex is less than or equal to xtol, and
        dist_x = MAXVAL( ABS(p - SPREAD(p(:,ilo),dim=2,ncopies=ndim+1)) )
        conv_x = dist_x <= MAX( xtol, 10.0_dp * SPACING( ABS(MAXVAL(p(:,ilo))) ) )

        ! (b) corresponding difference in function values is less than or equal to ftol
        !conv_f = ABS(y(ihi) - y(ilo)) <= ftol * ABS(y(ilo))
        conv_f = ABS(y(ihi) - y(ilo)) <= MAX( ftol, 10.0_dp * SPACING( ABS(y(ilo)) ) )

        ! only stop when both convergence tests are satisfied
        converged = conv_f .and. conv_x

        ! check for termination
        if (converged) then
            eflag = 1
        else if (nfev >= maxfun) then
            eflag = 0
        else if (iter >= maxfun) then
            eflag = 0
        end if

        if (eflag >= 0) then

            ! done, save solution
            x = p(:,ilo)
            fval = y(ilo)

        else

            ! begin new iteration
            recompute_psum = .false.

            ! first extrapolate by factor -1 through the face of the simplex across from
            ! the high point (i.e., reflect the simplex from the high point)
            fac = -1.0_dp
            ytry = amotry(func,p,y,psum,lb,ub,ndim,ihi,fac,nfev)

            if (ytry <= y(ilo)) then
                ! gives a result better than the best point, so try an
                ! additional extrapolation by factor of 2
                fac = 2.0_dp
                ytry = amotry(func,p,y,psum,lb,ub,ndim,ihi,fac,nfev)
            else if (ytry >= y(inhi)) then
                ! the reflected point is worse than the second-highest, so look for an 
                ! intermediate lower point (i.e., do one-dimensional contraction)
                ysave = y(ihi)
                fac = 0.5_dp
                ytry = amotry(func,p,y,psum,lb,ub,ndim,ihi,fac,nfev)
                if (ytry >= ysave) then
                    ! can't seem to get rid of that high point.
                    ! therefore, contract around the lowest (best) point.
                    do i = 1,ndim+1
                        if (i /= ilo) then
                            do j = 1,ndim
                                psum(j) = 0.5_dp*(p(j,i) + p(j,ilo))
                                p(j,i)  = psum(j)
                            end do
                            y(i) = func%evaluate(psum)
                        end if
                    end do
                    nfev = nfev + ndim
                    recompute_psum = .true.
                end if
            end if

        end if

    end do

    end function amoeba_bc4

    !**************************************************************************
    ! init_simplex
    !**************************************************************************
    ! Initialize simplex p given initial point x
    ! p(n+1,n) -- rows are the vertices of the simplex
    subroutine init_simplex(func, n, x, lb, ub, p, fv)
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(in) :: lb, ub
    ! simplex with vertices along columns
    real(dp), dimension(n,n+1), intent(out) :: p
    ! function values at each point on simplex
    real(dp), dimension(n+1), intent(out) :: fv

    ! local variables
    real(dp), dimension(n) :: y
    real(dp) :: dy

    ! 5 percent deltas for non-zero terms
    real(dp), parameter :: usual_delta = 0.05_dp
    ! Even smaller delta for zero elements of x
    real(dp), parameter :: zero_term_delta = 0.00025_dp

    integer :: j

    ! ensure initial point satisfies bounds
    do j = 1,n
        if ( x(j) < lb(j) ) then
            x(j) = lb(j)
        else if ( x(j) > ub(j) ) then
            x(j) = ub(j)
        end if
    end do

    ! first point on simplex is initial point
    p(:,1) = x
    fv(1)  = func%evaluate(x)

    ! initialize simplex
    do j = 1,n
        y = x

        if (y(j) .ne. 0.0_dp) then
            dy = usual_delta*abs(y(j))
        else
            dy = zero_term_delta
        end if

        ! ensure bounds are satisfied
        if ( y(j) + dy <= ub(j) ) then
            ! move to the right
            y(j) = y(j) + dy
        else if ( y(j) - dy >= lb(j) ) then
            ! move to the left
            y(j) = y(j) - dy
        else if ( ub(j) - y(j) > y(j) - lb(j) ) then
            ! move to the right, but hit upper bound
            y(j) = ub(j)
        else
            ! move to the left, but hit lower bound
            y(j) = lb(j)
        end if

        ! save to simplex
        p(:,j+1) = y
        fv(j+1)  = func%evaluate(y)
    end do

    end subroutine init_simplex

    !**************************************************************************
    ! function amotry
    !**************************************************************************
    ! Extrapolates by a factor fac through the face of the simplex across
    ! from the high point, tries it, and replaces the high point if the
    ! new point is better.
    ! Adapted to handle bound constraints via penalty
    real(dp) function amotry(func, p, y, psum, lb, ub, ndim, ihi, fac, nfev)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: ndim
    real(dp), dimension(ndim,ndim+1), intent(inout) :: p
    real(dp), dimension(ndim+1), intent(inout) :: y
    real(dp), dimension(ndim), intent(inout) :: psum
    real(dp), dimension(ndim), intent(in) :: lb, ub
    integer, intent(in) :: ihi
    real(dp), intent(in) :: fac
    integer, intent(inout) :: nfev

    ! local arrays
    real(dp), dimension(ndim) :: ptry

    ! local variables
    real(dp) :: fac1, fac2, ytry
    integer :: j

    fac1 = (1.0_dp-fac)/real(ndim,kind=dp)
    fac2 = fac1-fac
    do j = 1,ndim
        ptry(j) = psum(j)*fac1 - p(j,ihi)*fac2
    end do

    ! evaluate function at trial point
    if (satisfies_bounds(ptry,lb,ub)) then
        !ytry = func(ptry)
        ytry = func%evaluate(ptry)
        nfev = nfev + 1
    else
        ytry = HUGE(0.0_dp)
        ! don't increment
        ! shouldn't normally create possibility of an infinite loop because
        ! only possible to reach here on an expansion.  After reaching
        ! here, next point will be a contraction (which is guaranteed
        ! to satisify the bounds).
    end if

    ! if it's better than the highest, replace the highest
    if (ytry < y(ihi)) then
        y(ihi) = ytry
        do j = 1,ndim
            psum(j)  = psum(j) - p(j,ihi) + ptry(j)
            p(j,ihi) = ptry(j)
        end do
    end if
    amotry = ytry

    end function amotry

    !**************************************************************************
    ! function powell
    !**************************************************************************
    ! Minimization of a function of n variables. Input consists of an initial
    ! starting point x(1:n); and ftol, the fractional tolerance in the function
    ! value such that failure to decrease by more than this amount on one iteration
    ! signals doneness. On output, x is set to the best point found, fval is the
    ! returned function value at x, and nfev is the number of function calls.
    ! The routine linmin is used.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function powell1(func, n, x, ftol, eflag, nfev) result(fval)
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: x  ! initial point
    real(dp), intent(in) :: ftol
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    integer :: maxiter

    ! default option in Numerical Recipes book
    maxiter = 5000

    ! call powell function
    fval = powell(func, n, x, ftol, maxiter, eflag, nfev)

    end function powell1

    !**************************************************************************
    ! function powell
    !**************************************************************************
    ! Minimization of a function of n variables. Input consists of an initial
    ! starting point x(1:n); and ftol, the fractional tolerance in the function
    ! value such that failure to decrease by more than this amount on one iteration
    ! signals doneness. On output, x is set to the best point found, fval is the
    ! returned function value at x, and nfev is the number of function calls.
    ! The routine linmin is used.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function powell(func, n, x, ftol, maxiter, eflag, nfev) result(fval)
    !real(dp), external :: func
    class(multi_functor), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: x  ! initial point
    real(dp), intent(in) :: ftol
    integer, intent(in) :: maxiter
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    ! parameters
    !integer, parameter :: ITMAX = 5000
    !real(dp), parameter :: TINY = 1.0e-20_dp

    ! local variables
    integer :: iter,i,ibig,j,nfev0
    real(dp) :: del,fx,fxtt,t
    logical :: converged

    ! local arrays
    !real(dp), allocatable, dimension(:) :: xt, xtt, xit
    !real(dp), allocatable, dimension(:,:) :: xi   ! initial set of directions [n unit vectors]
    real(dp), dimension(n) :: xt, xtt, xit
    real(dp), dimension(n,n) :: xi   ! initial set of directions [n unit vectors]

    ! allocate memory for arrays
    !allocate( xt(n), xtt(n), xit(n), xi(n,n) )

    ! initialize xi [set of directions] to unit vectors
    ! xi = columns contain the initial direction vectors
    xi = 0.0_dp
    do i = 1,n
        xi(i,i) = 1.0_dp
    end do

    ! evaluate function at initial point
    fval = func%evaluate(x)

    xt = x  ! save the initial point

    iter = 0
    nfev = 1 ! keep track of function evaluations
    eflag = -1

    do while (eflag < 0)
        iter = iter + 1
        fx = fval
        ibig = 0
        del = 0.0_dp       ! will store the biggest function decrease

        ! loop over all directions in xi
        do i = 1,n
            xit = xi(:,i)
            fxtt = fval
            ! minimize along direction xit
            fval = linmin(func,n,x,xit,nfev0)
            nfev = nfev + nfev0

            ! record largest decrease
            if ( fxtt - fval > del) then
                del = fxtt - fval
                ibig = i
            end if
        end do

        ! test for convergence (fx - fval) guaranteed to be >= 0
        ! might need to re-think
        converged = 2.0_dp*(fx-fval) <= ftol*(abs(fx)+abs(fval))
        if (converged) then
            eflag = 1
            return
        else if (iter >= maxiter) then
            eflag = 0
            return
        end if

        ! construct the extrapolated point and average direction moved
        ! save the old starting point
        do j = 1,n
            xtt(j) = 2.0_dp*x(j) - xt(j)
            xit(j) = x(j) - xt(j)
            xt(j) = x(j)
        end do

        ! function value at the extrapolated point
        fxtt = func%evaluate(xtt)
        nfev = nfev + 1

        if (fxtt < fx) then
            t = 2.0_dp*(fx-2.0_dp*fval+fxtt)*(fx-fval-del)**2-del*(fx-fxtt)**2
            if (t < 0.0_dp) then
                ! move to minimum of new directon and save new direction
                !call linmin(x,xit,n,fval)
                fval = linmin(func,n,x,xit,nfev0)
                nfev = nfev + nfev0
                do j = 1,n
                    xi(j,ibig) = xi(j,n)
                    xi(j,n) = xit(j)
                end do
            end if
        end if

    end do

    end function powell

    !**************************************************************************
    ! function frprmn
    !**************************************************************************
    ! Given a starting point p that is a vector of length n,
    ! Fletcher-Reeves-Polak-Ribiere minimization is performed on a function func,
    ! using its gradient (which must be supplied).  The convergence tolerance
    ! on the function value is input as ftol.  Returned quantities are p (the
    ! location of the minimum), iter (the number of iterations performed) and
    ! fret (the minmum value of the function).  The routine linmin is called
    ! to perform line minimizations.
    !
    ! This is coded to do Polak-Ribiere.
    ! Change one line (see below), and this becomes Fletcher-Reeves.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function frprmn1(func, n, p, ftol, eflag, nfev) result(fval)
    class(multi_functor_fdf), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: p
    real(dp), intent(in) :: ftol
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    integer :: maxfun

    ! set maximum number of function evaluations
    maxfun = 500

    ! call Polak-Ribiere minimization routine
    fval = frprmn(func, n, p, ftol, maxfun, eflag, nfev)

    end function frprmn1

    !**************************************************************************
    ! function frprmn
    !**************************************************************************
    ! Given a starting point p that is a vector of length n,
    ! Fletcher-Reeves-Polak-Ribiere minimization is performed on a function func,
    ! using its gradient (which must be supplied).  The convergence tolerance
    ! on the function value is input as ftol.  Returned quantities are p (the
    ! location of the minimum), iter (the number of iterations performed) and
    ! fret (the minmum value of the function).  The routine linmin is called
    ! to perform line minimizations.
    !
    ! This is coded to do Polak-Ribiere.
    ! Change one line (see below), and this becomes Fletcher-Reeves.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function frprmn(func, n, p, ftol, maxfun, eflag, nfev) result(fval)
    class(multi_functor_fdf), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: p
    real(dp), intent(in) :: ftol
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag, nfev

    real(dp) :: fval ! output

    integer :: iter, nfev0
    logical :: converged

    !integer, parameter :: NMAX = 50
    !integer, parameter :: ITMAX = 200
    real(dp), parameter :: EPS = 1.0e-10_dp ! may need to change

    integer :: j
    real(dp) :: dgg,fp,gam,gg
    !real(dp) :: g(NMAX),h(NMAX),xi(NMAX)
    real(dp), dimension(n) :: g, h, xi

    !fp=func(p)
    !call dfunc(p,xi)
    fp = func%evaluate(p)
    call func%evaluate_gradient(p, xi)

    nfev = 1 ! keep track of function evaluations
    iter = 0
    eflag = -1

    do j = 1,n
        g(j)  = -xi(j)
        h(j)  = g(j)
        xi(j) = h(j)
    end do

    do while (eflag < 0)
        iter = iter + 1
        !call linmin(p,xi,n,fval)
        fval = linmin(func, n, p, xi, nfev0)
        nfev = nfev + nfev0

        converged = (2.0_dp * abs(fval-fp) <= ftol*(abs(fval)+abs(fp)+EPS))
        if (converged) then
            ! normal return
            eflag = 1
            return
        else if (nfev >= maxfun) then
            eflag = 0
            return
        end if

        !fp = func(p)
        !call dfunc(p,xi)
        fp = func%evaluate(p)
        call func%evaluate_gradient(p, xi)
        nfev = nfev + 1

        gg = 0.0_dp
        dgg = 0.0_dp
        do j = 1,n
            gg = gg + g(j)**2

            !********************************************
            ! this is the statement for Fletcher-Reeves:
            ! dgg = dgg + xi(j)**2
            !********************************************

            !********************************************
            ! this is the statement for Polak-Ribiere
            dgg=dgg + (xi(j)+g(j))*xi(j)
            !********************************************
        end do

        if (gg == 0.0_dp) then
            ! unlikely, if gradient is exactly zero, then we are
            ! already done
            eflag = 2
            return
        end if

        gam = dgg/gg
        do j = 1,n
            g(j)  = -xi(j)
            h(j)  = g(j) + gam*h(j)
            xi(j) = h(j)
        end do
    end do


    end function frprmn

    !**************************************************************************
    ! function linmin
    !**************************************************************************
    ! Given an n-dimensional point p(1:n) and an n-dimensional direction xi(1:n), moves and
    ! resets p to where the function func(p) takes on a minimum along the direction xi from
    ! p, and replaces xi by the actual vector displacement that p was moved. Also returns as
    ! fval the value of func at the returned location p. This is actually all accomplished by
    ! calling the routines mnbrak and brent.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function linmin(func,n,p,xi,nfev) result(fval)
    class(multi_functor), target, intent(in) :: func           ! multivariate function
    integer, intent(in) :: n                                   ! number of dimensions
    real(dp), dimension(n), target, intent(inout) :: p         ! initial point (input and output)
    real(dp), dimension(n), target, intent(inout) :: xi        ! direction
    integer, intent(out) :: nfev                               ! num. of func. evaluations
    real(dp)  :: fval                ! output, value of function at minimized

    ! parameters
    real(dp), parameter :: TOL = 1.0e-4_dp

    ! local variables
    real(dp) :: xmin, xlow, xhigh
    type(min_interval) :: ivl
    integer :: eflag, nfev0, maxfun
    type(linmin_functor) :: svfunc  ! single variate function constructed from multivariate function

    ! set up line minimization
    svfunc%n = n                ! number of dimensions
    svfunc%p => p               ! point
    svfunc%d => xi              ! direction
    svfunc%mvfunc => func       ! multi-variate function

    ! [xlow, xhigh] initial bracket for minimum
    xlow = 0.0_dp; xhigh = 1.0_dp;
    ivl = mnbrak(svfunc, xlow, xhigh, nfev0)
    nfev = nfev0

    ! minimize along direction
    maxfun = 500 ! default option
    fval = brent(svfunc, ivl%a, ivl%x, ivl%b, TOL, maxfun, xmin, eflag, nfev0)
    nfev = nfev + nfev0

    ! update p and xi
    xi = xmin*xi
    p  = p + xi

    end function linmin

    !**************************************************************************
    ! function linmin_functor_evaluate (member of linmin_functor class)
    !**************************************************************************
    function linmin_functor_evaluate(obj, x) result(y)
    class(linmin_functor), intent(in) :: obj
    real(dp), intent(in) :: x
    real(dp) :: y         ! output

    real(dp), dimension(obj%n) :: xt

    ! construct point given initial point p, direction d and scale x
    xt = obj%p + x * obj%d

    y = obj%mvfunc%evaluate(xt)

    end function linmin_functor_evaluate

    !**************************************************************************
    ! subroutine lnsrch
    !**************************************************************************
    ! Given an n-dimensional point xold(1:n), the value of the function and gradient there,
    ! fold and g(1:n), and a direction p(1:n), finds a new point x(1:n) along the direction
    ! p from xold where the function func has decreased "sufficiently." The new function value
    ! is returned in f. stpmax is an input quantity that limits the length of the steps so that you
    ! do not try to evaluate the function in regions where it is undefined or subject to overflow.
    ! p is usually the Newton direction. The output quantity check is false on a normal exit.
    ! It is true when x is too close to xold. In a minimization algorithm, this usually signals
    ! convergence and can be ignored. However, in a zero-finding algorithm the calling program
    ! should check whether the convergence is spurious.
    ! Parameters: ALF ensures sufficient decrease in function value; TOLX is the convergence
    ! criterion on Delta*x.
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine lnsrch_min(n,xold,fold,g,p,x,f,stpmax,eflag,func,nfev)
    integer, intent(in) :: n
    real(dp), dimension(n), intent(in) :: xold
    real(dp), intent(in) :: fold
    real(dp), dimension(n), intent(in) :: g
    real(dp), dimension(n), intent(inout) :: p
    real(dp), dimension(n), intent(inout) :: x
    real(dp), intent(out) :: f
    real(dp), intent(in) :: stpmax
    integer, intent(out) :: eflag
    class(multi_functor), intent(in) :: func
    integer, intent(out) :: nfev

    ! parameters
    real(dp), parameter :: ALF = 1.0e-4_dp
    real(dp), parameter :: TOLX = 1.0e-7_dp
    integer, parameter :: MAXITER = 100

    ! locals
    integer :: i, iter
    real(dp) :: a,alam,alam2,alamin,b,disc,f2,fold2,rhs1,rhs2
    real(dp) :: slope,sum,temp,test,tmplam

    ! initialization
    nfev = 0

    eflag = -2
    iter = 0
    sum = 0.0_dp
    do i = 1,n
        sum = sum + p(i)*p(i)
    end do
    sum = sqrt(sum)

    ! scale if attempted step is too big
    if(sum > stpmax)then
        do i = 1,n
            p(i) = p(i)*stpmax/sum
        end do
    end if

    slope = 0.0_dp
    do i = 1,n
        slope = slope + g(i)*p(i)
    end do

    test = 0.0_dp
    do i = 1,n
        temp = abs(p(i))/max(abs(xold(i)),1.0_dp)
        if (temp > test) then
            test = temp
        end if
    end do
    alamin = TOLX/test

    alam = 1.0_dp

    do
        iter = iter + 1

        do i = 1,n
            x(i) = xold(i) + alam*p(i)
        end do
        !f = func(x)
        f = func%evaluate(x)
        nfev = nfev + 1

        if (alam < alamin) then
            do i = 1,n
                x(i) = xold(i)
            end do
            eflag = 2
            exit
        else if (f <= fold + ALF*alam*slope) then
            ! normal exit
            eflag = 1
            exit
        else
            if (alam == 1.0_dp) then
                tmplam = -slope/(2.0_dp*(f-fold-slope))
            else
                rhs1 = f-fold-alam*slope
                rhs2 = f2-fold2-alam2*slope ! should this be fold, not fold2?
                a = (rhs1/alam**2-rhs2/alam2**2)/(alam-alam2)
                b = (-alam2*rhs1/alam**2+alam*rhs2/alam2**2)/(alam-alam2)
                if (a == 0.0_dp) then
                    tmplam = -slope/(2.0_dp*b)
                else
                    disc = b*b -3.0_dp*a*slope
                    if (disc < 0.0_dp) then
                        print *, "roundoff problem in lnsrch"
                        ! no solution, probably because slope > 0
                        tmplam = 0.0_dp
                        eflag = -1
                        exit
                    else
                        tmplam = (-b+sqrt(disc))/(3.0_dp*a)
                    end if
                end if
                if (tmplam > 0.5_dp*alam) then
                    tmplam = 0.5_dp*alam
                end if
            end if
        end if
        alam2 = alam
        f2 = f
        fold2 = fold
        alam = max(tmplam,0.1_dp*alam)

        if (iter >= MAXITER) then
            eflag = 0
            exit
        end if
    end do

    end subroutine lnsrch_min

    !**************************************************************************
    ! function dfpmin1
    !**************************************************************************
    function dfpmin1(func,n,p,gtol,eflag,nfev,ngev) result(fret)
    class(multi_functor_fdf), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: p
    real(dp), intent(in) :: gtol
    integer, intent(out) :: eflag,nfev,ngev

    real(dp) :: fret ! output

    integer :: iter, maxiter

    ! set maximum number of iterations
    ! default in original code
    iter = 200

    ! call DFP
    fret = dfpmin(func,n,p,gtol,maxiter,eflag,iter,nfev,ngev)

    end function dfpmin1

    !**************************************************************************
    ! function dfpmin
    !**************************************************************************
    ! Given a starting point p(1:n) that is a vector of length n, the
    ! Broyden-Fletcher-Goldfarb-Shanno variant of Davidon-Fletcher-Powell
    ! minimization is performed on a function func, using its gradient. The
    ! convergence requirement on zeroing the gradient is input as gtol. Returned
    ! quantities are p(1:n) (the location of the minimum), iter (the number of
    ! iterations that were performed), and fret (the minimum value of the function).
    ! The routine lnsrch is called to perform approximate line minimizations.
    ! Parameters: NMAX is the maximum anticipated value of n; ITMAX is the maximum allowed
    ! number of iterations; STPMX is the scaled maximum step length allowed in line searches;
    ! TOLX is the convergence criterion on x values.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    function dfpmin(func,n,p,gtol,maxiter,eflag,iter,nfev,ngev) result(fret)
    class(multi_functor_fdf), intent(in) :: func
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: p
    real(dp), intent(in) :: gtol
    integer, intent(in) :: maxiter
    integer, intent(out) :: eflag,iter,nfev,ngev

    real(dp) :: fret ! output

    real(dp), parameter :: STPMX = 100.0_dp
    real(dp), parameter :: EPS = 3.0e-8_dp
    real(dp), parameter :: TOLX = 4.0_dp*EPS


    integer :: i,j,nfev0, lnsrch_eflag
    real(dp) :: den,fac,fad,fae,fp,stpmax,sum,sumdg,sumxi,temp,test

    ! local arrays
    real(dp), dimension(:), allocatable :: dg, g,hdg,pnew,xi
    real(dp), dimension(:,:), allocatable :: hessin

    ! allocate arrays
    allocate( dg(n), g(n), hdg(n), pnew(n), xi(n), hessin(n,n) )

    ! calculate starting value and gradient
    !fp=func(p)
    !call dfunc(p,g)
    fp = func%evaluate(p)
    call func%evaluate_gradient(p, g)

    ! initialization
    nfev = 1 ! keep track of function evaluations
    ngev = 1 ! keep track of gradient evaluations
    iter = 0
    eflag = -1

    ! intialize the inverse Hessian to the unit matrix
    sum = 0.0_dp
    do i = 1,n
        do j = 1,n
            hessin(i,j) = 0.0_dp
        end do
        hessin(i,i) = 1.0_dp
        xi(i) = -g(i)
        sum = sum + p(i)**2
    end do

    ! determine maximum step distance
    stpmax = STPMX*max(sqrt(sum),real(n,kind=dp))

    ! main loop
    do while (eflag < 0)
        iter = iter + 1

        ! search in direction of gradient
        ! ignores value of check
        call lnsrch_min(n,p,fp,g,xi,pnew,fret,stpmax,lnsrch_eflag,func,nfev0)
        fp = fret
        nfev = nfev + nfev0 ! update function evaluation count

        do i = 1,n
            xi(i) = pnew(i)-p(i)    ! update the line direction
            p(i) = pnew(i)          ! and the current point
        end do

        ! test for convergence on Delta x
        test = 0.0_dp
        do i = 1,n
            temp = abs(xi(i))/max(abs(p(i)),1.0_dp)
            if (temp > test) then
                test = temp
            end if
        end do
        if (test < TOLX) then
            eflag = 1
            cycle
        end if

        ! save the old gradient
        do i = 1,n
            dg(i) = g(i)
        end do

        ! get new gradient
        !call dfunc(p,g)
        call func%evaluate_gradient(p,g)
        ngev = ngev + 1

        ! test for convergence on zero gradient
        test = 0.0_dp
        den = max(fret,1.0_dp)
        do i = 1,n
            temp = abs(g(i))*max(abs(p(i)),1.0_dp)/den
            if (temp > test) then
                test = temp
            end if
        end do
        if (test < gtol) then
            eflag = 2
            cycle
        end if

        ! compute difference of gradients
        do i = 1,n
            dg(i) = g(i) - dg(i)
        end do
        do i = 1,n
            hdg(i) = 0.0_dp
            do j = 1,n
                hdg(i) = hdg(i) + hessin(i,j)*dg(j)
            end do
        end do
        fac = 0.0_dp
        fae = 0.0_dp
        sumdg = 0.0_dp
        sumxi = 0.0_dp
        do i = 1,n
            fac = fac + dg(i)*xi(i)
            fae = fae + dg(i)*hdg(i)
            sumdg = sumdg + dg(i)**2
            sumxi = sumxi + xi(i)**2
        end do
        if (fac**2 > EPS*sumdg*sumxi ) then
            fac = 1.0_dp/fac
            fad = 1.0_dp/fae
            do i = 1,n
                dg(i) = fac*xi(i) - fad*hdg(i)
            end do
            do i = 1,n
                do j = 1,n
                    hessin(i,j) = hessin(i,j)+fac*xi(i)*xi(j)-fad*hdg(i)*hdg(j)+fae*dg(i)*dg(j)
                end do
            end do
        end if

        ! now calculate next direction
        do i = 1,n
            xi(i) = 0.0_dp
            do j = 1,n
                xi(i) = xi(i) - hessin(i,j)*g(j)
            end do
        end do

        ! test for maximum iterations
        if (iter >= maxiter) then
            eflag = 0
        end if
    end do

    return
    end function dfpmin



    end module min_tools

