
    !*****************************************************************************
    ! GAUSS_LEGENDRE - edited by Patrick Macnamara
    ! Adapted from LEGENDRE_RULE, adding kind parameters and converted to module.
    !*****************************************************************************

    module gauss_legendre
    use function_types
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: cdgqf, cgqf, eiqfs

    ! These routines approximate integrals of the following form:
    !
    ! I = \int_{a}^{b} f(t) dt
    !
    ! with the summation:
    ! I = \sum_{i=1}^{nt} wts(i) f(t(i))
    !
    ! The Gauss-Legendre quadrature computes the weights wts and the nodes t
    ! given the order nt.  The standard Gauss-Legendre quadrature routine
    ! computes the nodes and weights for an integral over [-1,1] but a
    ! change of variables can be used to define the integral over [a,b].
    !
    ! This module contains two main routines, which use the Golub-Welsch
    ! eigenvalue method:
    ! (1) CDGQF - compute Gauss-Legendre nodes and weights over [-1, 1]
    ! (2) CGQF  - compute Gauss-Legendre nodes and weights over [a, b]
    ! Then, the EIQFS routine can be used to evaluate the quadrature rule,
    ! but as can be seen in the formula above, a simple dot product can be
    ! used to evaluate the integral:
    !
    ! I = dot_product( wts, fvec )
    !
    ! where fvec is the vector of the function values evaluated at the nodes.

    contains

    !*****************************************************************************
    !
    !! CDGQF computes the Gauss-Legendre formula over [-1, 1].
    !
    !  Discussion:
    !
    !    This routine computes the nodes and weights of a Gauss-Legendre quadrature
    !    on [-1, 1].
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    04 January 2010
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !  Parameters:
    !
    !    Input, integer NT, the number of nodes.
    !
    !    Output, real(dp) T(NT), the nodes.
    !
    !    Output, real(dp) WTS(NT), the weights.
    !
    !*****************************************************************************
    subroutine cdgqf ( nt, t, wts )
    integer, intent(in) :: nt
    real(dp), intent(out) :: t(:)       ! length nt
    real(dp), intent(out) :: wts(:)     ! length nt

    real(dp) :: aj(nt)
    real(dp) :: bj(nt)
    real(dp) :: zemu

    ! Get the Jacobi matrix and zero-th moment.
    call class_matrix ( nt, aj, bj, zemu )

    ! Compute the nodes and weights.
    call sgqf ( nt, aj, bj, zemu, t, wts )

    end subroutine cdgqf

    !*****************************************************************************
    !
    !! CGQF computes Gauss-Legendre formula over the interval [A,B].
    !
    !  Discussion:
    !
    !    The user may specify the interval (A,B).
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    16 February 2010
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !  Parameters:
    !
    !    Input, integer NT, the number of nodes.
    !
    !    Input, real(dp) A, B, the interval endpoints.
    !
    !    Output, real(dp) T(NT), the nodes.
    !
    !    Output, real(dp) WTS(NT), the weights.
    !
    !*****************************************************************************
    subroutine cgqf ( nt, a, b, t, wts )

    integer, intent(in) :: nt
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: t(:), wts(:)   ! length nt

    !integer i
    !integer, allocatable :: mlt(:)
    !integer, allocatable :: ndx(:)

    !
    !  Compute the Gauss-Legendre nodes/weights over interval [-1, 1]
    !
    call cdgqf ( nt, t, wts )
    !
    !  Prepare to scale the quadrature formula to other weight function with
    !  valid A and B.
    !
    !allocate ( mlt(1:nt) )

    !mlt(1:nt) = 1

    !allocate ( ndx(1:nt) )

    !do i = 1, nt
    !    ndx(i) = i
    !end do

    ! Original code here passes the same arrays (t, wts) twice
    ! once as an input and once as an output
    !call scqf ( nt, t, mlt, wts, nt, ndx, t, wts, a, b )

    !deallocate ( mlt )
    !deallocate ( ndx )

    ! Use simpler version; t, wts over-written as with scqf above
    call scqf_simple ( nt, t, wts, a, b )

    end subroutine cgqf

    !*****************************************************************************
    !
    !! EIQFS evaluates a quadrature formula.
    !
    !  Discussion:
    !
    !    This routine evaluates an interpolatory quadrature formula with all nodes
    !    simple and all nodes included in the quadrature.
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    27 December 2009
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !  Parameters:
    !
    !    Input, integer NT, the number of nodes.
    !
    !    Input, real(dp) T(NT), the nodes.
    !
    !    Input, real(dp) WTS(NT), the weights.
    !
    !    Input, class(functor) F, the name of a routine which
    !    evaluates the function.
    !
    !    Output, real(dp) QFSUM, the value of the quadrature formula
    !    applied to F.
    !
    !*****************************************************************************
    function eiqfs ( nt, t, wts, f ) result(qfsum)
    integer, intent(in) :: nt
    real(dp), intent(in) :: t(:)        ! length nt
    real(dp), intent(in) :: wts(:)      ! length nt
    class(functor), intent(in) :: f
    real(dp) :: qfsum

    integer :: j

    qfsum = 0.0_dp
    do j = 1,nt
        qfsum = qfsum + wts(j) * f%evaluate( t(j) )
    end do

    end function eiqfs

    !*****************************************************************************
    !
    !! CLASS_MATRIX computes the Jacobi matrix for the Gauss-Legendre quadrature rule.
    !
    !  Discussion:
    !
    !    This routine computes the diagonal AJ and sub-diagonal BJ
    !    elements of the order M tridiagonal symmetric Jacobi matrix
    !    associated with the polynomials orthogonal with respect to
    !    the Guass-Legendre weight function.
    !
    !    M elements are defined in BJ even though only M-1 are needed.
    !
    !    The zero-th moment of the weight function is returned in ZEMU.
    !
    !    Thanks to Larz White for pointing out that "class_matrix" had somehow
    !    been damaged to 'atrix', 02 February 2013.
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    27 December 2009
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !  Parameters:
    !
    !    Input, integer M, the order of the Jacobi matrix.
    !
    !    Output, real(dp) AJ(M), BJ(M), the diagonal and subdiagonal
    !    of the Jacobi matrix.
    !
    !    Output, real(dp) ZEMU, the zero-th moment.
    !
    !*****************************************************************************
    subroutine class_matrix ( m, aj, bj, zemu )

    integer, intent(in) :: m
    real(dp), intent(out) :: aj(:)      ! length m
    real(dp), intent(out) :: bj(:)      ! length m
    real(dp), intent(out) :: zemu

    real(dp) :: abi
    real(dp) :: abj
    integer ::  i

    real(dp), parameter :: pi = 3.14159265358979323846264338327950_dp
    real(dp) :: temp
    real(dp) :: temp2

    temp = epsilon ( temp )

    temp2 = r8_gamma ( 0.5_dp )

    if ( 500.0_dp * temp < abs ( temp2 * temp2 - pi ) ) then
        write ( *, '(a)' ) ' '
        write ( *, '(a)' ) 'CLASS_MATRIX - Fatal error!'
        write ( *, '(a)' ) '  Gamma function does not match machine parameters.'
        stop
    end if

    ! Construct elements of Jacobi matrix
    ! don't actually need bj(m)
    zemu = 2.0_dp
    aj   = 0.0_dp
    do i = 1,m
        abi = real(i, kind=dp)
        abj = real(2 * i, kind=dp)
        bj(i) = abi / sqrt( abj**2 - 1.0_dp )
    end do

    end subroutine class_matrix

    !*****************************************************************************
    !
    !! IMTQLX diagonalizes a symmetric tridiagonal matrix.
    !
    !  Discussion:
    !
    !    This routine is a slightly modified version of the EISPACK routine to
    !    perform the implicit QL algorithm on a symmetric tridiagonal matrix.
    !
    !    The authors thank the authors of EISPACK for permission to use this
    !    routine.
    !
    !    It has been modified to produce the product Q' * Z, where Z is an input
    !    vector and Q is the orthogonal matrix diagonalizing the input matrix.
    !    The changes consist (essentially) of applying the orthogonal
    !    transformations directly to Z as they are generated.
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    27 December 2009
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !    Roger Martin, James Wilkinson,
    !    The Implicit QL Algorithm,
    !    Numerische Mathematik,
    !    Volume 12, Number 5, December 1968, pages 377-383.
    !
    !  Parameters:
    !
    !    Input, integer N, the order of the matrix.
    !
    !    Input/output, real(dp) D(N), the diagonal entries of the matrix.
    !    On output, the information in D has been overwritten.
    !
    !    Input/output, real(dp) E(N), the subdiagonal entries of the
    !    matrix, in entries E(1) through E(N-1).  On output, the information in
    !    E has been overwritten.
    !
    !    Input/output, real(dp) Z(N).  On input, a vector.  On output,
    !    the value of Q' * Z, where Q is the matrix that diagonalizes the
    !    input symmetric tridiagonal matrix.
    !
    !*****************************************************************************
    subroutine imtqlx ( n, d, e, z )

    integer, intent(in) :: n
    real(dp), intent(inout) :: d(:)     ! length n
    real(dp), intent(inout) :: e(:)     ! length n
    real(dp), intent(inout) :: z(:)     ! length n

    real(dp) :: b, c, f, g, p, prec, r, s
    integer :: i, ii, j, k, l, m, mml
    integer, parameter :: itn = 30

    prec = epsilon ( prec )

    if ( n == 1 ) then
        return
    end if

    e(n) = 0.0D+00

    do l = 1, n

        j = 0

        do

            do m = l, n

                if ( m == n ) then
                    exit
                end if

                if ( abs ( e(m) ) <= prec * ( abs ( d(m) ) + abs ( d(m+1) ) ) ) then
                    exit
                end if

            end do

            p = d(l)

            if ( m == l ) then
                exit
            end if

            if ( itn <= j ) then
                write ( *, '(a)' ) ' '
                write ( *, '(a)' ) 'IMTQLX - Fatal error!'
                write ( *, '(a)' ) '  Iteration limit exceeded.'
                write ( *, '(a,i8)' ) '  J = ', j
                write ( *, '(a,i8)' ) '  L = ', l
                write ( *, '(a,i8)' ) '  M = ', m
                write ( *, '(a,i8)' ) '  N = ', n
                stop
            end if

            j = j + 1
            g = ( d(l+1) - p ) / ( 2.0D+00 * e(l) )
            r =  sqrt ( g * g + 1.0D+00 )
            g = d(m) - p + e(l) / ( g + sign ( r, g ) )
            s = 1.0D+00
            c = 1.0D+00
            p = 0.0D+00
            mml = m - l

            do ii = 1, mml

                i = m - ii
                f = s * e(i)
                b = c * e(i)

                if ( abs ( g ) <= abs ( f ) ) then
                    c = g / f
                    r =  sqrt ( c * c + 1.0D+00 )
                    e(i+1) = f * r
                    s = 1.0D+00 / r
                    c = c * s
                else
                    s = f / g
                    r =  sqrt ( s * s + 1.0D+00 )
                    e(i+1) = g * r
                    c = 1.0D+00 / r
                    s = s * c
                end if

                g = d(i+1) - p
                r = ( d(i) - g ) * s + 2.0D+00 * c * b
                p = s * r
                d(i+1) = g + p
                g = c * r - b
                f = z(i+1)
                z(i+1) = s * z(i) + c * f
                z(i) = c * z(i) - s * f

            end do

            d(l) = d(l) - p
            e(l) = g
            e(m) = 0.0D+00

        end do

    end do
    !
    !  Sorting.
    !
    do ii = 2, n

        i = ii - 1
        k = i
        p = d(i)

        do j = ii, n
            if ( d(j) < p ) then
                k = j
                p = d(j)
            end if
        end do

        if ( k /= i ) then
            d(k) = d(i)
            d(i) = p
            p = z(i)
            z(i) = z(k)
            z(k) = p
        end if

    end do

    return
    end subroutine imtqlx

    !*****************************************************************************
    !
    !! R8_GAMMA evaluates Gamma(X) for a real argument.
    !
    !  Discussion:
    !
    !    This routine calculates the gamma function for a real argument X.
    !
    !    Computation is based on an algorithm outlined in reference 1.
    !    The program uses rational functions that approximate the gamma
    !    function to at least 20 significant decimal digits.  Coefficients
    !    for the approximation over the interval (1,2) are unpublished.
    !    Those for the approximation for 12 <= X are from reference 2.
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    11 February 2008
    !
    !  Author:
    !
    !    Original FORTRAN77 version by William Cody, Laura Stoltz.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    William Cody,
    !    An Overview of Software Development for Special Functions,
    !    in Numerical Analysis Dundee, 1975,
    !    edited by GA Watson,
    !    Lecture Notes in Mathematics 506,
    !    Springer, 1976.
    !
    !    John Hart, Ward Cheney, Charles Lawson, Hans Maehly,
    !    Charles Mesztenyi, John Rice, Henry Thatcher,
    !    Christoph Witzgall,
    !    Computer Approximations,
    !    Wiley, 1968,
    !    LC: QA297.C64.
    !
    !  Parameters:
    !
    !    Input, real(dp) X, the argument of the function.
    !
    !    Output, real(dp) R8_GAMMA, the value of the function.
    !
    !*****************************************************************************
    function r8_gamma ( x )

    real(dp), intent(in) :: x
    real(dp) :: r8_gamma     ! output

    real(dp), dimension ( 7 ) :: c = (/ &
        -1.910444077728D-03, &
        8.4171387781295D-04, &
        -5.952379913043012D-04, &
        7.93650793500350248D-04, &
        -2.777777777777681622553D-03, &
        8.333333333333333331554247D-02, &
        5.7083835261D-03 /)
    real(dp), parameter :: eps = 2.22D-16
    real(dp) :: fact
    integer :: i
    integer :: n
    real(dp), dimension ( 8 ) :: p = (/ &
        -1.71618513886549492533811D+00, &
        2.47656508055759199108314D+01, &
        -3.79804256470945635097577D+02, &
        6.29331155312818442661052D+02, &
        8.66966202790413211295064D+02, &
        -3.14512729688483675254357D+04, &
        -3.61444134186911729807069D+04, &
        6.64561438202405440627855D+04 /)
    logical :: parity
    real(dp), parameter :: pi = 3.1415926535897932384626434D+00
    real(dp), dimension ( 8 ) :: q = (/ &
        -3.08402300119738975254353D+01, &
        3.15350626979604161529144D+02, &
        -1.01515636749021914166146D+03, &
        -3.10777167157231109440444D+03, &
        2.25381184209801510330112D+04, &
        4.75584627752788110767815D+03, &
        -1.34659959864969306392456D+05, &
        -1.15132259675553483497211D+05 /)

    real(dp) :: res, sum, xden, xnum, y, y1, ysq, z
    real(dp), parameter :: sqrtpi = 0.9189385332046727417803297D+00
    real(dp), parameter :: xbig = 171.624D+00
    real(dp), parameter :: xinf = 1.0D+30
    real(dp), parameter :: xminin = 2.23D-308

    parity = .false.
    fact = 1.0D+00
    n = 0
    y = x
    !
    !  Argument is negative.
    !
    if ( y <= 0.0D+00 ) then

        y = - x
        y1 = aint ( y )
        res = y - y1

        if ( res /= 0.0D+00 ) then

            if ( y1 /= aint ( y1 * 0.5D+00 ) * 2.0D+00 ) then
                parity = .true.
            end if

            fact = - pi / sin ( pi * res )
            y = y + 1.0D+00

        else

            res = xinf
            r8_gamma = res
            return

        end if

    end if
    !
    !  Argument is positive.
    !
    if ( y < eps ) then
        !
        !  Argument < EPS.
        !
        if ( xminin <= y ) then
            res = 1.0D+00 / y
        else
            res = xinf
            r8_gamma = res
            return
        end if

    else if ( y < 12.0D+00 ) then

        y1 = y
        !
        !  0.0 < argument < 1.0.
        !
        if ( y < 1.0D+00 ) then

            z = y
            y = y + 1.0D+00
            !
            !  1.0 < argument < 12.0.
            !  Reduce argument if necessary.
            !
        else

            n = int ( y ) - 1
            y = y - real ( n, kind = 8 )
            z = y - 1.0D+00

        end if
        !
        !  Evaluate approximation for 1.0 < argument < 2.0.
        !
        xnum = 0.0D+00
        xden = 1.0D+00
        do i = 1, 8
            xnum = ( xnum + p(i) ) * z
            xden = xden * z + q(i)
        end do

        res = xnum / xden + 1.0D+00
        !
        !  Adjust result for case  0.0 < argument < 1.0.
        !
        if ( y1 < y ) then

            res = res / y1
            !
            !  Adjust result for case 2.0 < argument < 12.0.
            !
        else if ( y < y1 ) then

            do i = 1, n
                res = res * y
                y = y + 1.0D+00
            end do

        end if

    else
        !
        !  Evaluate for 12.0 <= argument.
        !
        if ( y <= xbig ) then

            ysq = y * y
            sum = c(7)
            do i = 1, 6
                sum = sum / ysq + c(i)
            end do
            sum = sum / y - y + sqrtpi
            sum = sum + ( y - 0.5D+00 ) * log ( y )
            res = exp ( sum )

        else

            res = xinf
            r8_gamma = res
            return

        end if

    end if
    !
    !  Final adjustments and return.
    !
    if ( parity ) then
        res = - res
    end if

    if ( fact /= 1.0D+00 ) then
        res = fact / res
    end if

    r8_gamma = res

    return
    end function r8_gamma

    !*****************************************************************************
    !
    !! SCQF scales a quadrature formula to a nonstandard interval.
    !
    !  Discussion:
    !
    !    The arrays WTS and SWTS may coincide.
    !
    !    The arrays T and ST may coincide.
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    27 December 2009
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !  Parameters:
    !
    !    Input, integer NT, the number of nodes.
    !
    !    Input, real(dp) T(NT), the original nodes.
    !
    !    Input, integer MLT(NT), the multiplicity of the nodes.
    !
    !    Input, real(dp) WTS(NWTS), the weights.
    !
    !    Input, integer NWTS, the number of weights.
    !
    !    Input, integer NDX(NT), used to index the array WTS.
    
    !    Output, real(dp) ST(NT), the scaled nodes.
    !
    !    Output, real(dp) SWTS(NWTS), the scaled weights.
    !
    !    Input, real(dp) A, B, the interval endpoints.
    !
    !*****************************************************************************
    subroutine scqf ( nt, t, mlt, wts, nwts, ndx, st, swts, a, b )

    integer, intent(in) :: nt
    real(dp), intent(inout) :: t(:)         ! length nt
    integer, intent(in) :: mlt(:)           ! length nt
    integer, intent(in) :: nwts
    real(dp), intent(inout) :: wts(:)       ! length nwts
    integer, intent(in) :: ndx(:)           ! length nt
    real(dp), intent(inout) :: st(:)        ! length nt
    real(dp), intent(inout) :: swts(:)      ! length nwts
    real(dp), intent(in) :: a
    real(dp), intent(in) :: b

    ! arguments t, wts, st, swts set to intent(inout) in case user
    ! calls this subroutine with (t, wts) the same as (st, swts).
    ! e.g., call scqf( nt, t, mlt, wts, nt, ndx, t, wts, a, b)

    integer :: i, k, l
    real(dp) :: p, shft, slp, temp, tmp

    temp = epsilon ( temp )

    if ( abs ( b - a ) <= temp ) then
        write ( *, '(a)' ) ' '
        write ( *, '(a)' ) 'SCQF - Fatal error!'
        write ( *, '(a)' ) '  |B - A| too small.'
        stop
    end if
    if (size(swts,dim=1) /= nwts) then
        write ( *, '(a)' ) ' '
        write ( *, '(a)' ) 'SCQF - Fatal error!'
        write ( *, '(a)' ) '  Invalid dimension for SWTS.'
        stop
    end if

    shft = ( a + b ) / 2.0_dp
    slp = ( b - a ) / 2.0_dp

    p = slp

    do k = 1, nt

        st(k) = shft + slp * t(k)
        l = abs ( ndx(k) )

        if ( l /= 0 ) then
            tmp = p
            do i = l, l + mlt(k) - 1
                swts(i) = wts(i) * tmp
                tmp = tmp * slp
            end do
        end if

    end do

    end subroutine scqf

    !*****************************************************************************
    !
    !! SCQF_SIMPLE scales a quadrature formula to a nonstandard interval.
    !
    !  Discussion:
    !
    !    Simple version when ndx(i) = i and mlt(i) = 1, so that nwts=nt.
    !
    !  Author:
    !    Patrick Macnamara
    !
    !  Parameters:
    !
    !    Input, integer NT, the number of nodes.
    !
    !    Input/Output, real(dp) T(NT)
    !          On input: the original nodes.
    !          On output: the scaled nodes.
    !
    !    Input/Output, real(dp) WTS(NT)
    !         On input: the original weights.
    !         On output: overwritten with the scaled weights.
    !
    !    Output, real(dp) ST(NT), the scaled nodes.
    !
    !    Input, real(dp) A, B, the interval endpoints.
    !
    !*****************************************************************************
    subroutine scqf_simple ( nt, t, wts, a, b )

    integer,  intent(in)  :: nt
    real(dp), intent(inout)  :: t(nt)
    real(dp), intent(inout)  :: wts(nt)
    real(dp), intent(in)  :: a
    real(dp), intent(in)  :: b

    real(dp) :: shft, slp, tol
    integer :: k

    tol = epsilon(1.0_dp)
    if (abs(b - a) <= tol) then
        write (*,'(a)') ''
        write (*,'(a)') 'SCQF_SIMPLE - Fatal error!'
        write (*,'(a)') '  |B - A| too small.'
        stop
    end if

    shft = (a + b) / 2.0_dp
    slp  = (b - a) / 2.0_dp

    do k = 1, nt
        ! Affine transform of nodes
        t(k)   = shft + slp * t(k)

        ! Single uniform scaling of weights
        wts(k) = slp * wts(k)
    end do

    end subroutine scqf_simple

    !*****************************************************************************
    !
    !! SGQF computes nodes and weights of a Gauss Quadrature formula.
    !
    !  Discussion:
    !
    !    This routine computes all the nodes and weights of a Gauss quadrature
    !    formula with simple nodes from the Jacobi matrix and the zero-th
    !    moment of the weight function, using the Golub-Welsch technique.
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license.
    !
    !  Modified:
    !
    !    04 January 2010
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Sylvan Elhay, Jaroslav Kautsky.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Sylvan Elhay, Jaroslav Kautsky,
    !    Algorithm 655: IQPACK, FORTRAN Subroutines for the Weights of
    !    Interpolatory Quadrature,
    !    ACM Transactions on Mathematical Software,
    !    Volume 13, Number 4, December 1987, pages 399-415.
    !
    !  Parameters:
    !
    !    Input, integer NT, the number of nodes.
    !
    !    Input, real(dp) AJ(NT), the diagonal of the Jacobi matrix.
    !
    !    Input/output, real(dp) BJ(NT), the subdiagonal of the Jacobi
    !    matrix, in entries 1 through NT-1.  On output, BJ has been overwritten.
    !
    !    Input, real(dp) ZEMU, the zero-th moment of the weight function.
    !
    !    Output, real(dp) T(NT), the nodes.
    !
    !    Output, real(dp) WTS(NT), the weights.
    !
    !*****************************************************************************
    subroutine sgqf ( nt, aj, bj, zemu, t, wts )

    integer, intent(in) :: nt
    real(dp), intent(in) :: aj(:)           ! length nt
    real(dp), intent(inout) :: bj(:)        ! length nt
    real(dp), intent(in) :: zemu
    real(dp), intent(out) :: t(:)           ! length nt
    real(dp), intent(out) :: wts(:)         ! length nt

    integer :: i
    !
    !  Exit if the zero-th moment is not positive.
    !
    if ( zemu <= 0.0_dp ) then
        write ( *, '(a)' ) ' '
        write ( *, '(a)' ) 'SGQF - Fatal error!'
        write ( *, '(a)' ) '  ZEMU <= 0.'
        stop
    end if
    !
    !  Set up vectors for IMTQLX.
    !
    t(1:nt) = aj(1:nt)

    wts(1) = sqrt ( zemu )
    wts(2:nt) = 0.0_dp
    !
    !  Diagonalize the Jacobi matrix.
    !
    call imtqlx ( nt, t, bj, wts )

    do i = 1,nt
        wts(i) = wts(i)**2
    end do

    end subroutine sgqf

    end module gauss_legendre

