
    module root_tools
    use function_types
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: find_root_interval, find_root_interval_pos, find_root_interval_neg
    public :: rtbis, rtbis1, rtbis1_pos, rtbis1_neg, rtbis2
    public :: zbrent, zbrent1, zbrent1_pos, zbrent1_neg, zbrent2
    public :: newt
    public :: broydn

    contains

    !**************************************************************************
    ! subroutine find_root_interval
    !**************************************************************************
    ! Searches for sign change.  Roughly follows algorithm in Matlab's fzero.
    ! Simultaneously searches in both directions away from the initial guess x0
    ! until a sign change is found.  That is, if a = x0 - dx and b = x0 + dx,
    ! dx is increased (at an increasing rate) until f(a) and f(b) differ in sign.
    subroutine find_root_interval(func, x0, xmin, xmax, fmin, fmax, nfev)
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0
    real(dp), intent(out) :: xmin, xmax, fmin, fmax
    integer, intent(out) :: nfev

    real(dp) :: a, b, x, fa, fb, fx, dx
    !integer :: nfev ! function evaluations
    logical no_sign_change

    real(dp), parameter :: EPS = 0.02_dp
    real(dp), parameter :: M_SQRT2 = 1.414213562373095_dp
    integer, parameter :: NFEVMAX = 200

    ! follow Matlab, set dx based on x0
    if (x0 /= 0.0_dp) then
        dx = EPS * abs(x0)
    else
        dx = EPS
    end if

    ! test initial point
    x  = x0
    fx = func%evaluate(x)
    nfev = 1 ! number of function evaluations

    a = x; fa = fx;
    b = x; fb = fx;

    ! check whether there is a sign change
    no_sign_change = (fa * fb > 0.0_dp)

    ! search for change of sign
    do while (no_sign_change)

        ! update dx
        dx = M_SQRT2 * dx

        ! try decreasing a
        a   = a - dx
        fa  = func%evaluate(a)
        nfev = nfev + 1

        ! check for different sign with new f(a)
        no_sign_change = (fa * fb > 0.0_dp)

        if ( no_sign_change ) then
            ! sign change not found, so try increasing b
            b   = b + dx
            fb  = func%evaluate(b)
            nfev = nfev + 1

            ! check for sign change with new b
            no_sign_change = (fa * fb > 0.0_dp)

            if (nfev >= NFEVMAX) then
                print *, "find_root_interval: can't find sign change"
                no_sign_change = .false.
            end if

        end if

    end do

    ! save resulting interval
    xmin = a; fmin = fa;
    xmax = b; fmax = fb;

    end subroutine find_root_interval

    !**************************************************************************
    ! subroutine find_root_interval_pos
    !**************************************************************************
    ! search for interval, assuming
    ! and that f(x) < 0 to left of root and f(x) > 0 to right of root.
    subroutine find_root_interval_pos(func, x0, xmin, xmax, fmin, fmax, nfev)
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0
    real(dp), intent(out) :: xmin, xmax, fmin, fmax
    integer, intent(out) :: nfev

    real(dp) :: a, b, fa, fb, x, fx, dx
    logical :: min_f, max_f
    !integer :: nfev

    real(dp), parameter :: EPS = 0.1_dp
    real(dp), parameter :: M_SQRT2 = 1.414213562373095_dp
    integer, parameter :: NFEVMAX = 200

    a = 0.0_dp; b = 0.0_dp;
    fa = 0.0_dp; fb = 0.0_dp;

    min_f = .false.
    max_f = .false.

    ! vary dx based on size of initial guess
    if (abs(x0) > EPS) then
        dx = EPS * abs(x0)
    else
        dx = EPS
    end if

    ! test initial guess
    x  = x0
    fx = func%evaluate(x)
    nfev = 1

    if (fx > 0.0_dp) then
        b     = x
        fb    = fx
        max_f = .true.
    else if (fx < 0.0_dp) then
        a     = x
        fa    = fx
        min_f = .true.
    else if (fx == 0.0_dp) then
        ! fx == 0 exactly
        ! set a = b, min and max found
        a = x; b = x;
        fa = fx; fb = fx;
        min_f = .true.; max_f = .true.;
        print*, "find_root_interval_pos: fx = 0 at initial guess"
    else
        ! shouldn't be possible to reach here
        !abort("find_interval_pos: error\n");
    end if

    ! usually, either min or max found
    ! at least one must be found
    ! search for other boundary
    do while ( .not. min_f .or. .not. max_f )

        ! update dx
        dx = M_SQRT2 * dx

        if (.not. max_f) then
            ! searching for b
            x = x + dx
        else
            ! searching for a
            x = x - dx
        end if

        fx = func%evaluate(x)
        nfev = nfev + 1

        if (fx > 0.0_dp) then
            max_f = .true.
            b = x
            fb = fx
        else if (fx < 0.0_dp) then
            min_f = .true.
            a = x
            fa = fx
        end if

        if (nfev >= NFEVMAX) then
            print *, "find_root_interval_pos: cannot find sign change"
            min_f = .true.
            max_f = .true.
        end if

    end do

    xmin = a; fmin = fa;
    xmax = b; fmax = fb;

    end subroutine find_root_interval_pos

    !**************************************************************************
    ! subroutine find_root_interval_neg
    !**************************************************************************
    ! search for interval, assuming
    ! and that f(x) > 0 to left of root and f(x) < 0 to right of root.
    subroutine find_root_interval_neg(func, x0, xmin, xmax, fmin, fmax, nfev)
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0
    real(dp), intent(out) :: xmin, xmax, fmin, fmax
    integer, intent(out) :: nfev

    real(dp) :: a, b, fa, fb, x, fx, dx
    logical :: min_f, max_f
    !integer :: nfev

    real(dp), parameter :: EPS = 0.1_dp
    real(dp), parameter :: M_SQRT2 = 1.414213562373095_dp
    integer, parameter :: NFEVMAX = 200

    a = 0.0_dp; b = 0.0_dp;
    fa = 0.0_dp; fb = 0.0_dp;

    min_f = .false.
    max_f = .false.

    ! vary dx based on size of initial guess
    if (abs(x0) > EPS) then
        dx = EPS * abs(x0)
    else
        dx = EPS
    end if

    ! test initial guess
    x  = x0
    fx = func%evaluate(x)
    nfev = 1

    if (fx < 0.0_dp) then
        b     = x
        fb    = fx
        max_f = .true.
    else if (fx > 0.0_dp) then
        a     = x
        fa    = fx
        min_f = .true.
    else if (fx == 0.0_dp) then
        ! fx == 0 exactly
        ! set a = b, min and max found
        a = x; b = x;
        fa = fx; fb = fx;
        min_f = .true.; max_f = .true.;
        print*, "find_root_interval_neg: fx = 0 at initial guess"
    else
        ! shouldn't be possible to reach here
        !abort("find_interval_pos: error\n");
    end if

    ! usually, either min or max found
    ! at least one must be found
    ! search for other boundary
    do while ( .not. min_f .or. .not. max_f )

        ! update dx
        dx = M_SQRT2 * dx

        if (.not. max_f) then
            ! searching for b
            x = x + dx
        else
            ! searching for a
            x = x - dx
        end if

        fx = func%evaluate(x)
        nfev = nfev + 1

        if (fx < 0.0_dp) then
            max_f = .true.
            b = x
            fb = fx
        else if (fx > 0.0_dp) then
            min_f = .true.
            a = x
            fa = fx
        end if

        if (nfev >= NFEVMAX) then
            print *, "find_root_interval_neg: cannot find sign change"
            min_f = .true.
            max_f = .true.
        end if

    end do

    xmin = a; fmin = fa;
    xmax = b; fmax = fb;

    end subroutine find_root_interval_neg

    !**************************************************************************
    ! function rtbis1
    !**************************************************************************
    ! Using bisection, find the root of a function func, given a guess for the
    ! root x0. The root, returned as rtbis1, will be refined until its accuracy is
    ! +/- xacc. The number of function evaluations is returned as nfev.
    real(dp) function rtbis1(func, x0, xacc, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0, xacc
    integer, intent(out) :: nfev

    ! local variables
    integer :: nfev0
    real(dp) :: xmin, xmax, fmin, fmax

    ! first find interval containing the root
    call find_root_interval(func, x0, xmin, xmax, fmin, fmax, nfev0)
    nfev = nfev0

    ! now call rtbis
    rtbis1 = rtbis(func, xmin, xmax, fmin, fmax, xacc, nfev0)
    nfev = nfev + nfev0

    end function rtbis1

    !**************************************************************************
    ! function rtbis1_pos
    !**************************************************************************
    ! Using bisection, find the root of a function func, given a guess for the
    ! root x0. This version assumes that f(x) < 0 to the left of the root and
    ! f(x) > 0 to the right of the root.  The root, returned as rtbis1_pos,
    ! will be refined until its accuracy is +/- xacc. The number of function
    ! evaluations is returned as nfev.
    real(dp) function rtbis1_pos(func, x0, xacc, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0, xacc
    integer, intent(out) :: nfev

    ! local variables
    integer :: nfev0
    real(dp) :: xmin, xmax, fmin, fmax

    ! first find interval containing the root
    call find_root_interval_pos(func, x0, xmin, xmax, fmin, fmax, nfev0)
    nfev = nfev0

    ! now call rtbis
    rtbis1_pos = rtbis(func, xmin, xmax, fmin, fmax, xacc, nfev0)
    nfev = nfev + nfev0

    end function rtbis1_pos

    !**************************************************************************
    ! function rtbis1_neg
    !**************************************************************************
    ! Using bisection, find the root of a function func, given a guess for the
    ! root x0. This version assumes that f(x) > 0 to the left of the root and
    ! f(x) < 0 to the right of the root.  The root, returned as rtbis1_neg,
    ! will be refined until its accuracy is +/- xacc. The number of function
    ! evaluations is returned as nfev.
    real(dp) function rtbis1_neg(func, x0, xacc, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0, xacc
    integer, intent(out) :: nfev

    ! local variables
    integer :: nfev0
    real(dp) :: xmin, xmax, fmin, fmax

    ! first find interval containing the root
    call find_root_interval_neg(func, x0, xmin, xmax, fmin, fmax, nfev0)
    nfev = nfev0

    ! now call rtbis
    rtbis1_neg = rtbis(func, xmin, xmax, fmin, fmax, xacc, nfev0)
    nfev = nfev + nfev0

    end function rtbis1_neg

    !**************************************************************************
    ! function rtbis2
    !**************************************************************************
    ! Using bisection, find the root of a function func known to lie between
    ! x1 and x2. The root, returned as rtbis2, will be refined until its
    ! accuracy is +/- xacc.  The number of function evaluations is returned as nfev.
    real(dp) function rtbis2(func, x1, x2, xacc, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x1, x2, xacc
    integer, intent(out) :: nfev

    ! local variables
    real(dp) :: f1, f2

    ! evaluate function at inputs
    f1 = func%evaluate(x1)
    f2 = func%evaluate(x2)

    rtbis2 = rtbis(func, x1, x2, f1, f2, xacc, nfev)
    nfev = nfev + 2

    end function rtbis2

    !**************************************************************************
    ! function rtbis
    !**************************************************************************
    ! Using bisection, find the root of a function func known to lie between
    ! x1 and x2.  The function values at x1 and x2 are input as f1 and f2.
    ! The root, returned as rtbis, will be refined until its
    ! accuracy is +/- xacc.  The number of function evaluations is returned as nfev.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    real(dp) function rtbis(func, x1, x2, f1, f2, xacc, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x1, x2, f1, f2, xacc
    integer, intent(out) :: nfev

    integer, parameter :: NFEVMAX = 200     ! maximum allowed number of iterations
    real(dp) :: dx, f, fmid, xmid

    nfev = 0

    !fmid = func%evaluate(x2)
    !f    = func%evaluate(x1)
    fmid = f2
    f    = f1
    if (f*fmid >= 0.0_dp) then
        print *, 'root must be bracketed in rtbis'
    end if

    ! orient the search so that f > 0 lies at x + dx
    if (f < 0.0_dp) then
        rtbis = x1
        dx    = x2 - x1
    else
        rtbis = x2
        dx    = x1 - x2
    end if

    ! bisection loop
    do while( nfev < NFEVMAX )
        dx = dx*0.5_dp
        xmid = rtbis+dx
        fmid = func%evaluate(xmid)
        nfev = nfev + 1
        if (fmid <= 0.0_dp) then
            rtbis = xmid
        end if
        if (abs(dx) < xacc .or. fmid == 0.0_dp) then
            return
        end if
    end do

    print *, 'rtbis: maximum number of iterations reached'

    end function rtbis

    !**************************************************************************
    ! function zbrent1
    !**************************************************************************
    ! Using Brent’s method, find the root of a function func, given an initial
    ! guess x0 for the root.  The root, returned as zbrent1, will be refined 
    ! until its accuracy is tol. The number of function values is returned as
    ! nfev.
    real(dp) function zbrent1(func, x0, tol, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0, tol
    integer, intent(out) :: nfev

    ! local variables
    integer :: nfev0
    real(dp) :: xmin, xmax, fmin, fmax

    ! first find interval containing the root
    call find_root_interval(func, x0, xmin, xmax, fmin, fmax, nfev0)
    nfev = nfev0

    ! now call rtbis
    zbrent1 = zbrent(func, xmin, xmax, fmin, fmax, tol, nfev0)
    nfev = nfev + nfev0

    end function zbrent1

    !**************************************************************************
    ! function zbrent1_pos
    !**************************************************************************
    ! Using Brent’s method, find the root of a function func, given an initial
    ! guess x0 for the root.  Thus function assumes that f(x) < 0 to the left
    ! of the root and f(x) > 0 to the right of the root. The root, returned
    ! as zbrent1_pos, will be refined until its accuracy is tol. The number of
    ! function values is returned as nfev.
    real(dp) function zbrent1_pos(func, x0, tol, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0, tol
    integer, intent(out) :: nfev

    ! local variables
    integer :: nfev0
    real(dp) :: xmin, xmax, fmin, fmax

    ! first find interval containing the root
    call find_root_interval_pos(func, x0, xmin, xmax, fmin, fmax, nfev0)
    nfev = nfev0

    ! now call rtbis
    zbrent1_pos = zbrent(func, xmin, xmax, fmin, fmax, tol, nfev0)
    nfev = nfev + nfev0

    end function zbrent1_pos

    !**************************************************************************
    ! function zbrent1_neg
    !**************************************************************************
    ! Using Brent’s method, find the root of a function func, given an initial
    ! guess x0 for the root.  Thus function assumes that f(x) > 0 to the left
    ! of the root and f(x) < 0 to the right of the root. The root, returned
    ! as zbrent1_neg, will be refined until its accuracy is tol. The number of
    ! function values is returned as nfev.
    real(dp) function zbrent1_neg(func, x0, tol, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x0, tol
    integer, intent(out) :: nfev

    ! local variables
    integer :: nfev0
    real(dp) :: xmin, xmax, fmin, fmax

    ! first find interval containing the root
    call find_root_interval_neg(func, x0, xmin, xmax, fmin, fmax, nfev0)
    nfev = nfev0

    ! now call rtbis
    zbrent1_neg = zbrent(func, xmin, xmax, fmin, fmax, tol, nfev0)
    nfev = nfev + nfev0

    end function zbrent1_neg

    !**************************************************************************
    ! function zbrent2
    !**************************************************************************
    ! Using Brent’s method, find the root of a function func known to lie
    ! between x1 and x2.  The root, returned as zbrent2, will be refined until
    ! its accuracy is tol. The number of function evluations is returned as nfev.
    real(dp) function zbrent2(func, x1, x2, xacc, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x1, x2, xacc
    integer, intent(out) :: nfev

    ! local variables
    real(dp) :: f1, f2

    ! evaluate function at inputs
    f1 = func%evaluate(x1)
    f2 = func%evaluate(x2)

    zbrent2 = zbrent(func, x1, x2, f1, f2, xacc, nfev)
    nfev = nfev + 2

    end function zbrent2

    !**************************************************************************
    ! function zbrent
    !**************************************************************************
    ! Using Brent’s method, find the root of a function func known to lie
    ! between x1 and x2.  The function values at these points are f1 and f2.
    ! The root, returned as zbrent, will be refined until
    ! its accuracy is tol. The number of function evluations is returned as nfev.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    real(dp) function zbrent(func, x1, x2, f1, f2, tol, nfev)
    !real(dp), external :: func
    !interface
    !    function func(x)
    !        import :: dp
    !        real(dp), intent(in) :: x
    !        real(dp) :: func
    !    end function func
    !end interface
    class(functor), intent(in) :: func
    real(dp), intent(in) :: x1, x2, f1, f2, tol
    integer, intent(out) :: nfev

    integer, parameter :: NFEVMAX = 200
    real(dp), parameter :: EPS = 3.0e-8_dp

    real(dp) :: a, b, c, d, e, p, q, r, s, tol1, xm
    real(dp) :: fa, fb, fc

    nfev = 0

    a  = x1
    b  = x2
    !fa = func%evaluate(a)
    !fb = func%evaluate(b)
    fa = f1
    fb = f2
    if ((fa > 0.0_dp .and. fb > 0.0_dp) .or. (fa < 0.0_dp .and. fb < 0.0_dp)) then
        print *, 'root must be bracketed for zbrent'
    end if

    c  = b
    fc = fb
    do while( nfev < NFEVMAX )
        if ((fb > 0.0_dp .and. fc > 0.0_dp) .or. (fb < 0.0_dp .and. fc < 0.0_dp)) then
            ! rename a, b, c and adjust bounding interval d
            c  = a
            fc = fa
            d  = b - a
            e  = d
        end if
        if (abs(fc) < abs(fb)) then
            a  = b
            b  = c
            c  = a
            fa = fb
            fb = fc
            fc = fa
        end if
        tol1 = 2.0_dp*EPS*abs(b) + 0.5_dp*tol     ! convergence check
        xm = 0.5_dp*(c-b)
        if (abs(xm) <= tol1 .or. fb == 0.0_dp) then
            zbrent = b
            return
        end if
        if (abs(e) >= tol1 .and. abs(fa) > abs(fb)) then
            s = fb / fa     ! attempt inverse quadratic interpolation
            if (a == c) then
                p = 2.0_dp*xm*s
                q = 1.0_dp-s
            else
                q = fa/fc
                r = fb/fc
                p = s*(2.0_dp*xm*q*(q-r)-(b-a)*(r-1.0_dp))
                q = (q-1.0_dp)*(r-1.0_dp)*(s-1.0_dp)
            end if
            ! check whether in bounds
            if (p > 0.0_dp) then
                q = -q
            end if
            p = abs(p)
            if (2.0_dp*p < min(3.0_dp*xm*q-abs(tol1*q),abs(e*q))) then
                ! accept interpolation
                e = d
                d = p/q
            else
                ! interpolation failed, use bisection
                d = xm
                e = d
            end if
        else
            ! bounds decreasing too slowly, use bisection
            d = xm
            e = d
        end if

        ! move last best guess to a
        a  = b
        fa = fb
        if (abs(d) > tol1) then
            b = b + d   ! evaluate new trial root
        else
            b = b + sign(tol1,xm)
        end if
        fb = func%evaluate(b)
        nfev = nfev + 1
    end do

    print *, 'zbrent: maximum number of iterations reached'

    zbrent = b

    return

    end function zbrent

    !**************************************************************************
    ! subroutine ludcmp
    !**************************************************************************
    ! Given a matrix a(1:n,1:n), with physical dimension np by np, this routine replaces it by
    ! the LU decomposition of a rowwise permutation of itself. a and n are input. a is output,
    ! arranged as in equation (2.3.14) above; indx(1:n) is an output vector that records the
    ! row permutation effected by the partial pivoting; d is output as +1/- 1 depending on whether
    ! the number of row interchanges was even or odd, respectively. This routine is used in
    ! combination with lubksb to solve linear equations or invert a matrix.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine ludcmp(a,n,indx,d)
    integer, intent(in) :: n                        ! input
    real(dp), dimension(n,n), intent(inout) :: a     ! input & output
    integer, dimension(n), intent(out) :: indx      ! output
    real(dp), intent(out) :: d                       ! output

    real(dp), parameter :: TINY = 1.0e-20_dp
    integer :: i, imax, j, k
    real(dp) :: aamax, dum, sum_val
    !real(dp), allocatable, dimension(:) :: vv
    real(dp), dimension(n) :: vv

    ! allocate memory for arrays
    !allocate( vv(n) )

    d = 1.0_dp
    do i = 1,n
        aamax = 0.0_dp
        do j = 1,n
            if (abs(a(i,j)) > aamax) then
                aamax = abs(a(i,j))
            end if
        end do
        if (aamax == 0.0_dp) then
            print *, 'singular matrix in ludcmp'
        end if
        vv(i) = 1.0_dp / aamax
    end do

    do j = 1,n
        do i = 1,j-1
            sum_val = a(i,j)
            do k = 1,i-1
                sum_val = sum_val-a(i,k)*a(k,j)
            end do
            a(i,j) = sum_val
        end do

        aamax = 0.0_dp
        do i = j,n
            sum_val = a(i,j)
            do k = 1,j-1
                sum_val = sum_val-a(i,k)*a(k,j)
            end do
            a(i,j) = sum_val
            dum = vv(i)*abs(sum_val)
            if (dum >= aamax) then
                imax = i
                aamax = dum
            end if
        end do
        if (j /= imax) then
            do k = 1,n
                dum = a(imax,k)
                a(imax,k) = a(j,k)
                a(j,k) = dum
            end do
            d = -d
            vv(imax) = vv(j)
        end if
        indx(j) = imax
        if (a(j,j) == 0.0_dp) then
            a(j,j) = TINY
        end if
        if (j /= n) then
            dum = 1.0_dp/a(j,j)
            do i = j+1,n
                a(i,j) = a(i,j)*dum
            end do
        end if
    end do
    return

    end subroutine ludcmp

    !**************************************************************************
    ! subroutine lubksb
    !**************************************************************************
    ! Solves the set of n linear equations A * X = B. Here a is input, not as the matrix A but
    ! rather as its LU decomposition, determined by the routine ludcmp. indx is input as the
    ! permutation vector returned by ludcmp. b(1:n) is input as the right-hand side vector B,
    ! and returns with the solution vector X. a, n, np, and indx are not modified by this routine
    ! and can be left in place for successive calls with different right-hand sides b. This routine
    ! takes into account the possibility that b will begin with many zero elements, so it is efficient
    ! for use in matrix inversion.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine lubksb(a, n, indx, b)
    integer, intent(in) :: n                        ! input
    real(dp), dimension(n,n), intent(in) :: a        ! input
    integer, dimension(n), intent(in) :: indx       ! input
    real(dp), dimension(n), intent(inout) :: b       ! input and output

    integer :: i, ii, j, ll
    real(dp) :: sum_val

    ii = 0
    do i = 1,n
        ll = indx(i)
        sum_val = b(ll)
        b(ll) = b(i)
        if (ii /= 0) then
            do j = ii,i-1
                sum_val = sum_val-a(i,j)*b(j)
            end do
        else if (sum_val /= 0.0_dp) then
            ii = i
        end if
        b(i) = sum_val
    end do

    do i = n,1,-1
        sum_val = b(i)
        do j = i+1,n
            sum_val = sum_val-a(i,j)*b(j)
        end do
        b(i) = sum_val/a(i,i)
    end do
    return

    end subroutine lubksb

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
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine lnsrch(n,xold,fold,g,p,x,f,stpmax,check,fvec,funcv,nfev)
    integer, intent(in) :: n
    real(dp), dimension(n), intent(in) :: xold
    real(dp), intent(in) :: fold
    real(dp), dimension(n), intent(in) :: g
    real(dp), dimension(n), intent(inout) :: p
    real(dp), dimension(n), intent(inout) :: x
    real(dp), intent(out) :: f
    real(dp), intent(in) :: stpmax
    logical, intent(out) :: check
    real(dp), dimension(n), intent(out) :: fvec
    !interface
    !    subroutine funcv(n,x,fvec)
    !        import :: dp
    !        integer, intent(in) :: n
    !        real(dp), dimension(n), intent(in) :: x
    !        real(dp), dimension(n), intent(out) :: fvec
    !    end subroutine
    !end interface
    class(multi_vfunctor), intent(in) :: funcv
    integer, intent(inout) :: nfev    ! input and output

    ! parameters
    real(dp), parameter :: ALF = 1.0e-4_dp
    real(dp), parameter :: TOLX = 1.0e-7_dp
    integer, parameter :: MAXITER = 100

    ! locals
    integer :: i, iter, eflag
    real(dp) :: a,alam,alam2,alamin,b,disc,f2,fold2,rhs1,rhs2
    real(dp) :: slope,sum,temp,test,tmplam

    ! initialization
    nfev = 0
    check = .false.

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
        call calc_fmin(n,x,f,fvec,funcv)
        nfev = nfev + 1

        if (alam < alamin) then
            do i = 1,n
                x(i) = xold(i)
            end do
            eflag = 2
            check = .true.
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

    end subroutine lnsrch

    !**************************************************************************
    ! subroutine fdjac
    !**************************************************************************
    ! Computes forward-difference approximation to Jacobian. On input, x(1:n) is the point
    ! at which the Jacobian is to be evaluated, fvec(1:n) is the vector of function values at
    ! the point, and np is the physical dimension of the Jacobian array df(1:n,1:n) which is
    ! output. subroutine funcv(n,x,f) is a fixed-name, user-supplied routine that returns
    ! the vector of functions at x.
    ! Parameters: NMAX is the maximum value of n; EPS is the approximate square root of the
    ! machine precision.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine fdjac(n,x,fvec,funcv,df)
    integer, intent(in) :: n
    real(dp), dimension(n), intent(in) :: x
    real(dp), dimension(n), intent(in) :: fvec
    !interface
    !    subroutine funcv(n,x,fvec)
    !        import :: dp
    !        integer, intent(in) :: n
    !        real(dp), dimension(n), intent(in) :: x
    !        real(dp), dimension(n), intent(out) :: fvec
    !    end subroutine
    !end interface
    class(multi_vfunctor), intent(in) :: funcv
    real(dp), dimension(n,n), intent(out) :: df

    ! local variables
    real(dp), parameter :: EPS = 1.0e-4_dp
    integer :: i,j
    real(dp) :: h
    !real(dp), allocatable, dimension(:) :: fnext, xnext
    real(dp), dimension(n) :: fnext
    real(dp), dimension(n) :: xnext

    ! allocate memory for arrays
    !allocate( fnext(n), xnext(n) )

    do j = 1,n
        ! compute h
        h = EPS*abs(x(j))
        if (h == 0.0_dp) then
            h = EPS
        end if

        xnext = x
        xnext(j) = x(j) + h

        call funcv%evaluate(xnext,fnext)
        do i = 1,n
            df(i,j) = (fnext(i)-fvec(i))/h
        end do
    end do

    end subroutine fdjac

    !**************************************************************************
    ! subroutine calc_fmin
    !**************************************************************************
    ! Evaluates F and returns f = 1/2F*F at x.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine calc_fmin(n, x, f, fvec, funcv)
    integer, intent(in) :: n
    real(dp), dimension(n), intent(in) :: x
    real(dp), intent(out) :: f
    real(dp), dimension(n), intent(out) :: fvec
    !interface
    !    subroutine funcv(n,x,fvec)
    !        import :: dp
    !        integer, intent(in) :: n
    !        real(dp), dimension(n), intent(in) :: x
    !        real(dp), dimension(n), intent(out) :: fvec
    !    end subroutine
    !end interface
    class(multi_vfunctor), intent(in) :: funcv

    ! local variables
    integer :: i
    real(dp) :: sum_val

    ! evaluate function at x
    call funcv%evaluate(x,fvec)

    sum_val = 0.0_dp
    do i = 1,n
        sum_val = sum_val + fvec(i)**2
    end do
    f = 0.5_dp*sum_val

    end subroutine calc_fmin

    !**************************************************************************
    ! subroutine newt
    !**************************************************************************
    ! Given an initial guess x(1:n) for a root in n dimensions, find the root
    ! by a globally convergent Newton's method. The vector of functions to be
    ! zeroed, called fvec(1:n) in the routine below, is returned by a user-supplied
    ! function which is passed as a functor object. The output quantity check is 
    ! false on a normal return and true if the routine has converged to a local minimum of the
    ! function calc_fmin defined below. In this case try restarting from a different
    ! initial guess.
    ! MAXITS is the maximum number of iterations; TOLF sets the convergence criterion 
    ! on function values; TOLMIN sets the criterion for deciding whether spurious 
    ! convergence to a minimum of fmin has occurred; TOLX is the convergence criterion on x;
    ! STPMX is the scaled maximum step length allowed in line searches.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine newt(funcv, n, x, fvec, check, nfev)
    !interface
    !    subroutine funcv(n,x,fvec)
    !        import :: dp
    !        integer, intent(in) :: n
    !        real(dp), dimension(n), intent(in) :: x
    !        real(dp), dimension(n), intent(out) :: fvec
    !    end subroutine
    !end interface
    class(multi_vfunctor), intent(in) :: funcv
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec
    logical, intent(out) :: check
    integer, intent(out) :: nfev

    ! parameters
    integer, parameter :: MAXITS = 200
    real(dp), parameter :: TOLF   = 1.e-7_dp
    real(dp), parameter :: TOLMIN = 1.e-6_dp
    real(dp), parameter :: TOLX   = 1.e-7_dp
    real(dp), parameter :: STPMX  = 100.0_dp

    ! local variables
    integer :: i,j
    integer :: iter
    real(dp) :: d,den,f,fold,stpmax,sum_val,temp,test

    ! allocatable arrays
    !integer, allocatable, dimension(:) :: indx
    !real(dp), allocatable,  dimension(:,:) :: fjac
    !real(dp), allocatable,  dimension(:) :: g
    !real(dp), allocatable,  dimension(:) :: p
    !real(dp), allocatable,  dimension(:) :: xold
    integer, dimension(n) :: indx
    real(dp), dimension(n,n) :: fjac
    real(dp), dimension(n) :: g
    real(dp), dimension(n) :: p
    real(dp), dimension(n) :: xold

    ! allocate arrays
    !allocate ( indx(n), fjac(n,n), g(n), p(n), xold(n) )

    iter = 0
    nfev = 0   ! number of calls to funcv

    call calc_fmin(n,x,f,fvec,funcv)
    nfev = nfev + 1

    test = 0.0_dp
    do i = 1,n
        if (abs(fvec(i)) > test) then
            test = abs(fvec(i))
        end if
    end do
    if (test < 0.01_dp*TOLF) then
        check = .false.
        return
    end if
    sum_val = 0.0_dp
    do i = 1,n
        sum_val = sum_val+x(i)**2
    end do
    stpmax = STPMX*max(sqrt(sum_val),real(n,kind=dp))
    do iter = 1,MAXITS

        call fdjac(n,x,fvec,funcv,fjac)
        nfev = nfev + n

        do i = 1,n
            sum_val = 0.0_dp
            do j = 1,n
                sum_val = sum_val+fjac(j,i)*fvec(j)
            end do
            g(i) = sum_val
        end do
        do i = 1,n
            xold(i) = x(i)
        end do
        fold = f
        do i = 1,n
            p(i) = -fvec(i)
        end do

        call ludcmp(fjac,n,indx,d)
        call lubksb(fjac,n,indx,p)
        call lnsrch(n,xold,fold,g,p,x,f,stpmax,check,fvec,funcv,nfev)

        test = 0.0_dp
        do i = 1,n
            if (abs(fvec(i)) > test) then
                test = abs(fvec(i))
            end if
        end do
        if (test < TOLF) then
            check = .false.
            return
        end if
        if (check) then
            test = 0.0_dp
            den = max(f, 0.5_dp*n)
            do i = 1,n
                temp = abs(g(i))*max(abs(x(i)),1.0_dp)/den
                if (temp > test) then
                    test = temp
                end if
            end do
            if (test < TOLMIN) then
                check = .true.
            else
                check = .false.
            end if
            return
        end if
        test = 0.0_dp
        do i = 1,n
            temp = (abs(x(i)-xold(i)))/max(abs(x(i)),1.0_dp)
            if (temp > test) then
                test = temp
            end if
        end do
        if (test < TOLX) then
            return
        end if
    end do

    ! only reach here if maximum number of iterations reached
    print *, 'MAXITS exceeded in newt'

    end subroutine newt

    !**************************************************************************
    ! subroutine rotate
    !**************************************************************************
    ! Given n x n matrices r and qt of phsyical dimension np, carry out a Jacobi rotation on rows i
    ! and i+1 of each matrix. a and b are the parameters of the rotation: cos theta = a / sqrt(a^2+b^2),
    ! sin theta = b / sqrt(a^2 + b^2).
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine rotate(r,qt,n,i,a,b)
    integer, intent(in) :: n
    real(dp), dimension(n,n), intent(inout) :: r, qt
    integer, intent(in) :: i
    real(dp), intent(in) :: a, b

    ! local variables
    integer :: j
    real(dp) :: c,fact,s,w,y

    if (a == 0.0_dp) then
        c = 0.0_dp
        s = sign(1.0_dp,b)
    else if (abs(a) > abs(b)) then
        fact = b/a
        c = sign(1.0_dp/sqrt(1.0_dp+fact**2),a)
        s = fact*c
    else
        fact = a/b
        s = sign(1.0_dp/sqrt(1.0_dp+fact**2),b)
        c = fact*s
    end if
    do j = i,n
        y = r(i,j)
        w = r(i+1,j)
        r(i,j) = c*y-s*w
        r(i+1,j) = s*y+c*w
    end do
    do j = 1,n
        y = qt(i,j)
        w = qt(i+1,j)
        qt(i,j) = c*y-s*w
        qt(i+1,j) = s*y+c*w
    end do

    end subroutine rotate

    !**************************************************************************
    ! subroutine qrdcmp
    !**************************************************************************
    ! QR Decomposition
    ! Constructs the QR decomposition of a(1:n,1:n).  The upper
    ! triangular matrix R is returned in the upper triangle of a, except for the diagonal elements
    ! of R which are returned in d(1:n).  The orthogonal matrix Q is represented as a product of
    ! n-1 Householder matrices Q1 ... Qn-1, where Qj-1 = 1 - uj x u_j / c_j.  The ith component
    ! of uj is zero for i = 1, ..., j-1 while the nonzero components are returned in a(i,j) for
    ! i = j,...,n.  sing returns true if singularity is encountered during the decomposition,
    ! but the decomposition is still completed in this case.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine qrdcmp(a,n,c,d,sing)
    integer, intent(in) :: n
    real(dp), dimension(n,n), intent(inout) :: a
    real(dp), dimension(n), intent(out) :: c
    real(dp), dimension(n), intent(out) :: d
    logical, intent(out) :: sing

    integer :: i,j,k
    real(dp) :: scale,sigma,sum_val,tau

    sing = .false.
    do k = 1,n-1
        scale = 0.0_dp
        do i = k,n
            scale = max(scale, abs(a(i,k)))
        end do
        if (scale == 0.0_dp) then
            sing = .true.
            c(k) = 0.0_dp
            d(k) = 0.0_dp
        else
            do i = k,n
                a(i,k) = a(i,k)/scale
            end do
            sum_val = 0.0_dp
            do i = k,n
                sum_val = sum_val + a(i,k)**2
            end do
            sigma = sign(sqrt(sum_val),a(k,k))
            a(k,k) = a(k,k) + sigma
            c(k) = sigma*a(k,k)
            d(k) = -scale*sigma
            do j = k+1,n
                sum_val = 0.0_dp
                do i = k,n
                    sum_val = sum_val+a(i,k)*a(i,j)
                end do
                tau = sum_val/c(k)
                do i = k,n
                    a(i,j) = a(i,j)-tau*a(i,k)
                end do
            end do
        end if
    end do

    d(n) = a(n,n)
    if (d(n) == 0.0_dp) then
        sing = .true.
    end if

    end subroutine qrdcmp

    !**************************************************************************
    ! subroutine qrupdt
    !**************************************************************************
    ! Given the QR decomposition of some n x n matrix, calculates the QR decomposition of
    ! the matrix Q * (R + u x v). Note that
    ! Q^T  is input and returned in qt.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine qrupdt(r,qt,n,u,v)
    integer, intent(in) :: n
    real(dp), dimension(n,n), intent(inout) :: r, qt
    real(dp), dimension(n), intent(inout) :: u, v

    ! local variables
    integer :: i,j,k
    logical :: k_found

    ! find largest k such that u(k) != 0
    ! if u(k) == 0 for all k, then set k to 1
    k_found = .false.
    k = n
    do while (.not. k_found)
        if (u(k) /= 0.0_dp) then
            k_found = .true.
        else if (k == 1) then
            k_found = .true.
        else
            k = k - 1
        end if
    end do

    do i = k-1,1,-1
        call rotate(r,qt,n,i,u(i),-u(i+1))
        if (u(i) == 0.0_dp) then
            u(i) = abs(u(i+1))
        else if (abs(u(i)) > abs(u(i+1))) then
            u(i) = abs(u(i))*sqrt(1.0_dp+(u(i+1)/u(i))**2)
        else
            u(i) = abs(u(i+1))*sqrt(1.0_dp+(u(i)/u(i+1))**2)
        end if
    end do
    do j = 1,n
        r(1,j) = r(1,j) + u(1)*v(j)
    end do
    do i = 1,k-1
        call rotate(r,qt,n,i,r(i,i),-r(i+1,i))
    end do

    end subroutine qrupdt

    !**************************************************************************
    ! subroutine rsolv
    !**************************************************************************
    ! Solves the set of n linear equations R * x = b, where R is an upper triangular matrix stored
    ! in a and d.  a and d are input as the output of the routine qrdcmp and are not modified.
    ! b(1:n) is input as the right-hand side vector, and is overwritten with the solution vector
    ! on output.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine rsolv(a,n,d,b)
    integer, intent(in) :: n
    real(dp), dimension(n,n), intent(in) :: a
    real(dp), dimension(n), intent(in) :: d
    real(dp), dimension(n), intent(inout) :: b

    integer :: i,j
    real(dp) :: sum_val

    b(n) = b(n)/d(n)
    do i = n-1,1,-1
        sum_val = 0.0_dp
        do j = i+1,n
            sum_val = sum_val + a(i,j)*b(j)
        end do
        b(i) = (b(i) - sum_val)/d(i)
    end do

    end subroutine rsolv

    !**************************************************************************
    ! subroutine qrsolv
    !**************************************************************************
    ! Solves the set of n linear equations A*x = b, where a is a n x n matrix.
    ! a, c, and d are input as the output of the routine qrdcmp and are not modified. b(1:n)
    ! is input as the right-hand-side vector, and is overwritten with the solution vector on output.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine qrsolv(a,n,c,d,b)
    integer, intent(in) :: n
    real(dp), dimension(n,n), intent(in) :: a
    real(dp), dimension(n), intent(in) :: c
    real(dp), dimension(n), intent(in) :: d
    real(dp), dimension(n), intent(inout) :: b

    integer :: i,j
    real(dp) :: sum_val,tau

    do j = 1,n-1
        sum_val = 0.0_dp
        do i = j,n
            sum_val = sum_val + a(i,j)*b(i)
        end do
        tau = sum_val/c(j)
        do i = j,n
            b(i) = b(i) - tau*a(i,j)
        end do
    end do
    call rsolv(a,n,d,b)

    end subroutine qrsolv

    !**************************************************************************
    ! subroutine broydn
    !**************************************************************************
    ! Given an initial guess x(1:n) for a root in n dimensions, find the root by Broyden's method
    ! embedded in a globally convergent strategy. The vector of functions to be zeroed, called
    ! fvec(1:n) in the routine below, is returned by a user-supplied subroutine that must be
    ! called funcv and is passed as a functor object. The subroutine
    ! fdjac and the function calc_fmin from newt are used. The output quantity check is false on
    ! a normal return and true if the routine has converged to a local minimum of the function
    ! calc_fmin or if Broyden's method can make no further progress. In this case try restarting from
    ! a different initial guess.
    !
    ! Routine was adapted from "Numerical Recipes in Fortran" by
    ! William H. Press, Saul A. Teukolsky, William T. Vetterling and Brian P. Flannery
    subroutine broydn(funcv, n, x, fvec, check, nfev)
    !interface
    !    subroutine funcv(n,x,fvec)
    !        import :: dp
    !        integer, intent(in) :: n
    !        real(dp), dimension(n), intent(in) :: x
    !        real(dp), dimension(n), intent(out) :: fvec
    !    end subroutine
    !end interface
    class(multi_vfunctor), intent(in) :: funcv
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec
    logical, intent(out) :: check
    integer, intent(out) :: nfev

    ! parameters
    integer, parameter :: MAXITS = 200
    real(dp), parameter :: EPS    = 1.e-7_dp
    real(dp), parameter :: TOLF   = 1.e-7_dp
    real(dp), parameter :: TOLMIN = 1.e-6_dp
    real(dp), parameter :: TOLX   =  1.e-7_dp
    real(dp), parameter :: STPMX  = 100.0_dp

    ! local variables
    integer :: i,j,k
    integer :: iter
    real(dp) :: den,f,fold,stpmax,sum_val,temp,test
    logical :: restrt,sing,skip

    ! allocatable arrays
    !real(dp), allocatable, dimension(:) :: c, d, fvcold, g, p, s, t, w, xold
    !real(dp), allocatable, dimension(:,:) :: qt, r
    real(dp), dimension(n) :: c, d, fvcold, g, p, s, t, w, xold
    real(dp), dimension(n,n) :: qt, r

    ! allocate memory for arrays
    !allocate( c(n), d(n), fvcold(n), g(n), p(n), s(n), t(n), w(n), xold(n) )
    !allocate( qt(n,n), r(n,n) )

    iter = 0
    nfev = 0

    call calc_fmin(n,x,f,fvec,funcv)
    nfev = nfev + 1

    test = 0.0_dp
    do i = 1,n
        if (abs(fvec(i)) > test) then
            test = abs(fvec(i))
        end if
    end do
    if (test < 0.01_dp*TOLF) then
        check = .false.
        return
    end if
    sum_val = 0.0_dp
    do i = 1,n
        sum_val = sum_val + x(i)**2
    end do
    stpmax = STPMX*max(sqrt(sum_val),real(n,kind=dp))
    restrt = .true.
    do iter = 1,MAXITS
        if (restrt) then

            call fdjac(n,x,fvec,funcv,r)
            call qrdcmp(r,n,c,d,sing)
            nfev = nfev + n

            if (sing) then
                print *, 'singular Jacobian in broydn'
            end if
            do i = 1,n
                do j = 1,n
                    qt(i,j) = 0.0_dp
                end do
                qt(i,i) = 1.0_dp
            end do
            do k = 1,n-1
                if (c(k) /= 0.0_dp) then
                    do j = 1,n
                        sum_val = 0.0_dp
                        do i = k,n
                            sum_val = sum_val+r(i,k)*qt(i,j)
                        end do
                        sum_val = sum_val/c(k)
                        do i = k,n
                            qt(i,j) = qt(i,j)-sum_val*r(i,k)
                        end do
                    end do
                end if
            end do
            do i = 1,n
                r(i,i) = d(i)
                do j = 1,i-1
                    r(i,j) = 0.0_dp
                end do
            end do
        else
            do i = 1,n
                s(i) = x(i)-xold(i)
            end do
            do i = 1,n
                sum_val = 0.0_dp
                do j = i,n
                    sum_val = sum_val+r(i,j)*s(j)
                end do
                t(i) = sum_val
            end do
            skip = .true.
            do i = 1,n
                sum_val = 0.0_dp
                do j = 1,n
                    sum_val = sum_val+qt(j,i)*t(j)
                end do
                w(i) = fvec(i)-fvcold(i)-sum_val
                if (abs(w(i)) >= EPS*(abs(fvec(i))+abs(fvcold(i)))) then
                    skip = .false.
                else
                    w(i) = 0.0_dp
                end if
            end do
            if (.not. skip) then
                do i = 1,n
                    sum_val = 0.0_dp
                    do j = 1,n
                        sum_val = sum_val+qt(i,j)*w(j)
                    end do
                    t(i) = sum_val
                end do
                den = 0.0_dp
                do i = 1,n
                    den = den+s(i)**2
                end do
                do i = 1,n
                    s(i) = s(i)/den
                end do
                call qrupdt(r,qt,n,t,s)
                do i = 1,n
                    if (r(i,i) == 0.0_dp) then
                        print *, 'r singular in broydn'
                    end if
                    d(i) = r(i,i)
                end do
            end if
        end if
        do i = 1,n
            sum_val = 0.0_dp
            do j = 1,n
                sum_val = sum_val+qt(i,j)*fvec(j)
            end do
            g(i) = sum_val
        end do
        do i = n,1,-1
            sum_val = 0.0_dp
            do j = 1,i
                sum_val = sum_val+r(j,i)*g(j)
            end do
            g(i) = sum_val
        end do
        do i = 1,n
            xold(i) = x(i)
            fvcold(i) = fvec(i)
        end do
        fold = f
        do i = 1,n
            sum_val = 0.0_dp
            do j = 1,n
                sum_val = sum_val+qt(i,j)*fvec(j)
            end do
            p(i) =-sum_val
        end do
        call rsolv(r,n,d,p)
        call lnsrch(n,xold,fold,g,p,x,f,stpmax,check,fvec,funcv,nfev)

        test = 0.0_dp
        do i = 1,n
            if (abs(fvec(i)) > test) then
                test = abs(fvec(i))
            end if
        end do
        if (test < TOLF) then
            check = .false.
            return
        end if
        if (check) then
            if (restrt) then
                return
            else
                test = 0.0_dp
                den = max(f, 0.5_dp*n)
                do i = 1,n
                    temp = abs(g(i))*max(abs(x(i)),1.0_dp)/den
                    if (temp > test) then
                        test = temp
                    end if
                end do
                if (test < TOLMIN) then
                    return
                else
                    restrt = .true.
                end if
            end if
        else
            restrt = .false.
            test = 0.0_dp
            do i = 1,n
                temp = (abs(x(i)-xold(i)))/max(abs(x(i)),1.0_dp)
                if (temp > test) then
                    test = temp
                end if
            end do
            if (test < TOLX) then
                return
            end if
        end if
    end do

    ! only reach here if maximum iterations reached
    print *, 'MAXITS exceeded in broydn'

    end subroutine broydn

    end module root_tools

