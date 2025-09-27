    ! This module implements routines to solve a system
    ! of non-linear equations or solve a least squares
    ! problem.
    !
    ! The first 4 routines (hybrd, hybrd1, hybrj, hybrj1)
    ! can be used to solve a system of n equations for
    ! n unknowns using Powell's hybrid algorithm
    ! This algorithm is similar to the default
    ! method used by Matlab's fsolve.  The second 4 routines
    ! (lmdif, lmdif1, lmder, lmder1) can be used to
    ! minimize the sum of least squares.  This can also
    ! be used to solve a system of non-linear equations
    ! and is similar to the approach used by Matlab's
    ! fsolve (when selecting the Levenberg-Marquardt 
    ! algorithm).
    !
    ! The routines were adapted from the MINPACK library
    ! by Patrick Macnamara.
    !
    !  (1) hybrd  -- solve a system of non-linear equations
    !                using Powell's hybrid algorithm
    !                without using derivatives
    !                (complicated version)
    !  (2) hybrd1 -- solve a system of non-linear equations
    !                using Powell's hybrid algorithm
    !                without using derivatives
    !                (easy to use version)
    !  (3) hybrd2 -- solve a system of non-linear equations
    !                using Powell's hybrid algorithm
    !                without using derivatives
    !                (easy to use version with more options)
    !  (4) hybrj  -- solve a system of non-linear equations
    !                using Powell's hybrid algorithm
    !                using derivatives
    !                (complicated version)
    !  (5) hybrj1 -- solve a system of non-linear equations
    !                using Powell's hybrid algorithm
    !                using deriatives
    !                (easy to use version)
    !  (6) hybrj2 -- solve a system of non-linear equations
    !                using Powell's hybrid algorithm
    !                using deriatives
    !                (easy to use version with more options)
    !  (7) lmdif  -- solve non-linear least squares problem
    !                using the levenberg-marquardt algorithm
    !                without using derivatives
    !                (complicated version)
    !  (8) lmdif1 -- solve non-linear least squares problem
    !                using the levenberg-marquardt algorithm
    !                without using derivatives
    !                (easy to use version)
    !  (9) lmdif2 -- solve non-linear least squares problem
    !                using the levenberg-marquardt algorithm
    !                without using derivatives
    !                (easy to use version with more options)
    ! (10) lmder  -- solve non-linear least squares problem
    !                using the levenberg-marquardt algorithm
    !                using derivatives
    !                (complicated version)
    ! (11) lmder1 -- solve non-linear least squares problem
    !                using the levenberg-marquardt algorithm
    !                using derivatives
    !                (easy to use version)
    ! (12) lmder2 -- solve non-linear least squares problem
    !                using the levenberg-marquardt algorithm
    !                using derivatives
    !                (easy to use version with more options)
    module minpack
    use function_types
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: hybrd1, hybrd2, hybrd, hybrj1, hybrj2, hybrj
    public :: lmdif1, lmdif2, lmdif, lmder1, lmder2, lmder

    contains

    !     **********
    !
    !     subroutine hybrd1
    !
    !     The purpose of hybrd1 is to find a zero of a system of
    !     n nonlinear functions in n variables by a modification
    !     of the Powell hybrid method. This is done by using the
    !     more general nonlinear equation solver hybrd. The user
    !     must provide a subroutine which calculates the functions.
    !     the jacobian is then calculated by a forward-difference
    !     approximation.
    !
    !     The subroutine statement is
    !
    !       subroutine hybrd1(fcn,n,x,fvec,tol,info,nfev)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the function.
    !         This functor object should be an extension of
    !         the abstract type multi_vfunctor (see function_types.f90)
    !         and contain the definition for the evaluate
    !         subroutine.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         ---------
    !
    !       n is a positive integer input variable set to the number
    !         of functions and variables.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length n which contains
    !         the functions evaluated at the output x.
    !
    !       tol is a nonnegative input variable. termination occurs
    !         when the algorithm estimates that the relative error
    !         between x and the solution is at most tolx.
    !
    !       info is an integer output variable. info is set as follows.
    !
    !         info = 0   improper input parameters.
    !
    !         info = 1   algorithm estimates that the relative error
    !                    between x and the solution is at most xtol.
    !
    !         info = 2   function tolerance is less than default ftol.
    !
    !         info = 3   number of calls to fcn has reached or exceeded
    !                    200*(n+1).
    !
    !         info = 4   tolx is too small. no further improvement in
    !                    the approximate solution x is possible.
    !
    !         info = 5   iteration is not making good progress.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... hybrd
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********

    subroutine hybrd1(fcn,n,x,fvec,tol,info,nfev)
    integer, intent(in) :: n
    integer, intent(out) :: info,nfev
    real(dp), intent(in) :: tol
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec

    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: j,lr,maxfev,ml,mode,mu,nprint
    !integer :: index
    real(dp) :: ftol,xtol,epsfcn,factor,one,zero
    data factor,one,zero /1.0d2,1.0d0,0.0d0/
    !integer :: lwa
    !real(dp), allocatable, dimension(:) :: wa
    !real(dp), dimension( (n*(3*n + 13))/2 ) :: wa
    real(dp), dimension(n,n) :: fjac
    real(dp), dimension( (n*(n+1))/2 ) :: r
    real(dp), dimension(n) :: diag, qtf, wa1, wa2, wa3, wa4

    info = 0

    ! check inputs for errors
    if (n > 0 .and. tol >= zero) then

        ! set length of working array
        !lwa = (n*(3*n + 13))/2

        ! allocate memory for working array
        !allocate(wa(lwa))

        ! set other parameters
        maxfev = 200*(n + 1)
        xtol = tol
        ftol = 1.0d-10
        ml = n - 1
        mu = n - 1
        epsfcn = zero
        mode = 2
        do j = 1,n
            !wa(j) = one
            diag(j) = one
        end do
        nprint = 0
        lr = (n*(n + 1))/2
        !index = 6*n + lr

        ! call hybrd (complicated version)
        ! use working array wa to construct other array inputs/outputs
        ! diag = wa(1:n)
        ! fjac = wa(index+1:lwa)
        ! r = wa(6n+1:index)
        ! qtf = qa(n+1:n+n)
        ! wa1 = qa(2n+1:2n+n)
        ! wa2 = qa(3n+1:3n+n)
        ! wa3 = qa(4n+1:4n+n)
        ! wa4 = qa(5n+1:5n+n)
        !call hybrd(fcn,n,x,fvec,ftol,xtol,maxfev,ml,mu,epsfcn,wa(1),mode, &
        !    factor,nprint,info,nfev,wa(index+1),wa(6*n+1),lr, &
        !    wa(n+1),wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call hybrd(fcn,n,x,fvec,ftol,xtol,maxfev,ml,mu,epsfcn,diag,mode, &
            factor,nprint,info,nfev,fjac,r,lr, &
            qtf,wa1,wa2,wa3,wa4)

        ! update info variable if necessary
        if (info == 6) then
            info = 5
        end if
    end if

    end subroutine hybrd1

    !
    ! Second easy to use version, but with more options
    !
    subroutine hybrd2(fcn,n,x,fvec,ftol,xtol,maxfev,epsfcn,factor,nprint,info,nfev)
    integer, intent(in) :: n,maxfev,nprint
    integer, intent(out) :: info,nfev
    real(dp), intent(in) :: ftol,xtol,epsfcn,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec

    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: j,lr,ml,mode,mu
    !integer :: index
    real(dp) :: one,zero
    data one,zero /1.0d0,0.0d0/
    !integer :: lwa
    !real(dp), allocatable, dimension(:) :: wa
    !real(dp), dimension( (n*(3*n + 13))/2 ) :: wa
    real(dp), dimension(n,n) :: fjac
    real(dp), dimension( (n*(n+1))/2 ) :: r
    real(dp), dimension(n) :: diag, qtf, wa1, wa2, wa3, wa4

    info = 0

    ! check inputs for errors
    if (n > 0 .and. ftol >= zero .and. xtol >= zero) then

        ! set length of working array
        !lwa = (n*(3*n + 13))/2

        ! allocate memory for working array
        !allocate(wa(lwa))

        ! set other parameters
        ml = n - 1
        mu = n - 1
        mode = 2
        do j = 1,n
            !wa(j) = one
            diag(j) = one
        end do
        lr = (n*(n + 1))/2
        !index = 6*n + lr

        ! call hybrd (complicated version)
        ! use working array wa to construct other array inputs/outputs
        ! diag = wa(1:n)
        ! fjac = wa(index+1:lwa)
        ! r = wa(6n+1:index)
        ! qtf = qa(n+1:n+n)
        ! wa1 = qa(2n+1:2n+n)
        ! wa2 = qa(3n+1:3n+n)
        ! wa3 = qa(4n+1:4n+n)
        ! wa4 = qa(5n+1:5n+n)
        !call hybrd(fcn,n,x,fvec,ftol,xtol,maxfev,ml,mu,epsfcn,wa(1),mode, &
        !    factor,nprint,info,nfev,wa(index+1),wa(6*n+1),lr, &
        !    wa(n+1),wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call hybrd(fcn,n,x,fvec,ftol,xtol,maxfev,ml,mu,epsfcn,diag,mode, &
            factor,nprint,info,nfev,fjac,r,lr, &
            qtf,wa1,wa2,wa3,wa4)

        ! update info variable if necessary
        if (info == 6) then
            info = 5
        end if
    end if

    end subroutine hybrd2

    !     **********
    !
    !     subroutine hybrd
    !
    !     The purpose of hybrd is to find a zero of a system of
    !     n nonlinear functions in n variables by a modification
    !     of the Powell hybrid method. The user must provide a
    !     subroutine which calculates the functions. The jacobian is
    !     then calculated by a forward-difference approximation.
    !
    !     The subroutine statement is
    !
    !       subroutine hybrd(fcn,n,x,fvec,ftol,xtol,maxfev,ml,mu,epsfcn,
    !                        diag,mode,factor,nprint,info,nfev,fjac,
    !                        r,lr,qtf,wa1,wa2,wa3,wa4)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the function.
    !         This functor object should be an extension of
    !         the abstract type multi_vfunctor (see function_types.f90)
    !         and contain the definition for the evaluate
    !         subroutine.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         ---------
    !
    !       n is a positive integer input variable set to the number
    !         of functions and variables.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length n which contains
    !         the functions evaluated at the output x.
    !
    !       ftol is a nonnegative input variable. termination
    !         occurs when the sum of squares of function values
    !         are at most ftol.
    !
    !       xtol is a nonnegative input variable. termination
    !         occurs when the relative error between two consecutive
    !         iterates is at most tolx.
    !
    !       maxfev is a positive integer input variable. termination
    !         occurs when the number of calls to fcn is at least maxfev
    !         by the end of an iteration.
    !
    !       ml is a nonnegative integer input variable which specifies
    !         the number of subdiagonals within the band of the
    !         jacobian matrix. if the jacobian is not banded, set
    !         ml to at least n - 1.
    !
    !       mu is a nonnegative integer input variable which specifies
    !         the number of superdiagonals within the band of the
    !         jacobian matrix. if the jacobian is not banded, set
    !         mu to at least n - 1.
    !
    !       epsfcn is an input variable used in determining a suitable
    !         step length for the forward-difference approximation. this
    !         approximation assumes that the relative errors in the
    !         functions are of the order of epsfcn. if epsfcn is less
    !         than the machine precision, it is assumed that the relative
    !         errors in the functions are of the order of the machine
    !         precision.
    !
    !       diag is an array of length n. if mode = 1 (see
    !         below), diag is internally set. if mode = 2, diag
    !         must contain positive entries that serve as
    !         multiplicative scale factors for the variables.
    !
    !       mode is an integer input variable. if mode = 1, the
    !         variables will be scaled internally. if mode = 2,
    !         the scaling is specified by the input diag. other
    !         values of mode are equivalent to mode = 1.
    !
    !       factor is a positive input variable used in determining the
    !         initial step bound. this bound is set to the product of
    !         factor and the euclidean norm of diag*x if nonzero, or else
    !         to factor itself. in most cases factor should lie in the
    !         interval (.1,100.). 100. is a generally recommended value.
    !
    !       nprint is an integer input variable that enables controlled
    !         printing of iterates if it is positive. in this case,
    !         x and fvec are printed at the begining of the first
    !         iteration and every nprint iterations thereafter and
    !         immediately prior to return.
    !
    !       info is an integer output variable. info is set as follows.
    !
    !         info = 0   improper input parameters.
    !
    !         info = 1   relative error between two consecutive iterates
    !                    is at most xtol.
    !
    !         info = 2   function tolerance is less than default ftol.
    !
    !         info = 3   number of calls to fcn has reached or exceeded
    !                    maxfev.
    !
    !         info = 4   tolx is too small. no further improvement in
    !                    the approximate solution x is possible.
    !
    !         info = 5   iteration is not making good progress, as
    !                    measured by the improvement from the last
    !                    five jacobian evaluations.
    !
    !         info = 6   iteration is not making good progress, as
    !                    measured by the improvement from the last
    !                    ten iterations.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn.
    !
    !       fjac is an output n by n array which contains the
    !         orthogonal matrix q produced by the qr factorization
    !         of the final approximate jacobian.
    !
    !       r is an output array of length lr which contains the
    !         upper triangular matrix produced by the qr factorization
    !         of the final approximate jacobian, stored rowwise.
    !
    !       lr is a positive integer input variable not less than
    !         (n*(n+1))/2.
    !
    !       qtf is an output array of length n which contains
    !         the vector (q transpose)*fvec.
    !
    !       wa1, wa2, wa3, and wa4 are work arrays of length n.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... dogleg,dpmpar,enorm,fdjac1,
    !                            qform,qrfac,r1mpyq,r1updt
    !
    !       fortran-supplied ... dabs,dmax1,dmin1,min0,mod
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********

    subroutine hybrd(fcn,n,x,fvec,ftol,xtol,maxfev,ml,mu,epsfcn,diag,mode,&
    factor,nprint,info,nfev,fjac,r,lr,qtf,wa1,wa2,wa3,wa4)

    integer, intent(in) :: n,maxfev,ml,mu,mode,nprint,lr
    integer, intent(out) :: info,nfev
    real(dp), intent(in) :: ftol,xtol,epsfcn,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec
    real(dp), dimension(n), intent(inout) :: diag
    real(dp), dimension(n,n), intent(out) :: fjac
    real(dp), dimension(lr), intent(out) :: r
    real(dp), dimension(n), intent(out) :: qtf
    real(dp), dimension(n), intent(inout) :: wa1, wa2, wa3, wa4
    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn


    ! local variables
    integer :: i,iter,j,jm1,l,msum,ncfail,ncsuc,nslow1,nslow2
    integer :: iwa(1)
    logical :: jeval,sing
    real(dp) :: actred,delta,epsmch,fnorm,fnorm1,one,pnorm
    real(dp) :: prered,p1,p5,p001,p0001,ratio,sum_val,temp,xnorm
    real(dp) :: zero

    logical :: bad_inputs
    logical :: continue_outer, continue_inner

    data one,p1,p5,p001,p0001,zero /1.0d0,1.0d-1,5.0d-1,1.0d-3,1.0d-4,0.0d0/


    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    info = 0
    nfev = 0

    ! check inputs
    bad_inputs = (n <= 0 .or. xtol < zero .or. maxfev <= 0 &
        .or. ml < 0 .or. mu < 0 .or. factor <= zero .or. lr < (n*(n + 1))/2)

    if ( .not. bad_inputs ) then
        ! check diag
        if (mode == 2) then
            bad_inputs = any(diag <= zero)
        end if
    end if

    if (.not. bad_inputs) then

        ! evaluate the function at the starting point
        ! and calculate its norm.
        !call fcn(n,x,fvec)
        call fcn%evaluate(x,fvec)
        nfev = 1
        fnorm = enorm(n,fvec)

        ! determine the number of calls to fcn needed to compute
        ! the jacobian matrix.
        msum = min0(ml+mu+1,n)

        ! initialize iteration counter and monitors.
        iter = 1
        ncsuc = 0
        ncfail = 0
        nslow1 = 0
        nslow2 = 0

        ! beginning of the outer loop.
        !30      continue
        continue_outer = .true.
        do while (continue_outer)

            jeval = .true.

            ! calculate the jacobian matrix.
            call fdjac1(fcn,n,x,fvec,fjac,ml,mu,epsfcn,wa1,wa2)
            nfev = nfev + msum

            ! compute the qr factorization of the jacobian.
            call qrfac(n,n,fjac,n,.false.,iwa,1,wa1,wa2,wa3)

            ! on the first iteration and if mode is 1, scale according
            ! to the norms of the columns of the initial jacobian.
            if (iter == 1) then
                if (mode /= 2) then
                    do j = 1,n
                        diag(j) = wa2(j)
                        if (wa2(j) == zero) then
                            diag(j) = one
                        end if
                    end do
                end if

                ! on the first iteration, calculate the norm of the scaled x
                ! and initialize the step bound delta.
                do j = 1,n
                    wa3(j) = diag(j)*x(j)
                end do
                xnorm = enorm(n,wa3)
                delta = factor*xnorm
                if (delta == zero) then
                    delta = factor
                end if

            end if

            ! form (q transpose)*fvec and store in qtf.
            do i = 1,n
                qtf(i) = fvec(i)
            end do
            do j = 1,n
                if (fjac(j,j) /= zero) then
                    sum_val = zero
                    do i = j,n
                        sum_val = sum_val + fjac(i,j)*qtf(i)
                    end do
                    temp = -sum_val/fjac(j,j)
                    do i = j,n
                        qtf(i) = qtf(i) + fjac(i,j)*temp
                    end do
                end if
            end do

            ! copy the triangular factor of the qr factorization into r.
            sing = .false.
            do j = 1,n
                l = j
                jm1 = j - 1
                if (jm1 >= 1) then
                    do i = 1,jm1
                        r(l) = fjac(i,j)
                        l = l + n - i
                    end do
                end if

                r(l) = wa1(j)
                if (wa1(j) == zero) then
                    sing = .true.
                end if
            end do

            ! accumulate the orthogonal factor in fjac.
            call qform(n,n,fjac,n,wa1)

            ! rescale if necessary.
            if (mode /= 2) then
                do j = 1, n
                    diag(j) = dmax1(diag(j),wa2(j))
                end do
            end if

            ! beginning of the inner loop.
            !180     continue
            continue_inner = .true.
            do while (continue_inner)

                ! if requested, enable printing of iterates
                if (nprint > 0) then
                    if (mod(iter-1,nprint) == 0) then
                        call print_iterates(x,fvec,iter,nfev)
                    end if
                end if

                ! determine the direction p.
                call dogleg(n,r,lr,diag,qtf,delta,wa1,wa2,wa3)

                ! store the direction p and x + p. calculate the norm of p.
                do j = 1,n
                    wa1(j) = -wa1(j)
                    wa2(j) = x(j) + wa1(j)
                    wa3(j) = diag(j)*wa1(j)
                end do
                pnorm = enorm(n,wa3)

                ! on the first iteration, adjust the initial step bound.
                if (iter == 1) then
                    delta = dmin1(delta,pnorm)
                end if

                ! evaluate the function at x + p and calculate its norm.
                !call fcn(n,wa2,wa4)
                call fcn%evaluate(wa2,wa4)
                nfev = nfev + 1
                fnorm1 = enorm(n,wa4)

                ! compute the scaled actual reduction.
                actred = -one
                if (fnorm1 < fnorm) then
                    actred = one - (fnorm1/fnorm)**2
                end if

                ! compute the scaled predicted reduction.
                l = 1
                do i = 1,n
                    sum_val = zero
                    do j = i,n
                        sum_val = sum_val + r(l)*wa1(j)
                        l = l + 1
                    end do
                    wa3(i) = qtf(i) + sum_val
                end do
                temp = enorm(n,wa3)
                prered = zero
                if (temp < fnorm) then
                    prered = one - (temp/fnorm)**2
                end if

                ! compute the ratio of the actual to the predicted
                ! reduction.
                ratio = zero
                if (prered > zero) then
                    ratio = actred/prered
                end if

                ! update the step bound.
                if (ratio < p1) then
                    ncsuc = 0
                    ncfail = ncfail + 1
                    delta = p5*delta
                else
                    ncfail = 0
                    ncsuc = ncsuc + 1
                    if (ratio >= p5 .or. ncsuc > 1) then
                        delta = dmax1(delta,pnorm/p5)
                    end if
                    if (dabs(ratio-one) <= p1) then
                        delta = pnorm/p5
                    end if
                end if

                ! test for successful iteration.
                if (ratio >= p0001) then
                    ! successful iteration. update x, fvec, and their norms.
                    do j = 1,n
                        x(j) = wa2(j)
                        wa2(j) = diag(j)*x(j)
                        fvec(j) = wa4(j)
                    end do
                    xnorm = enorm(n,wa2)
                    fnorm = fnorm1
                    iter = iter + 1
                end if

                ! determine the progress of the iteration.
                nslow1 = nslow1 + 1
                if (actred >= p001) then
                    nslow1 = 0
                end if
                if (jeval) then
                    nslow2 = nslow2 + 1
                end if
                if (actred >= p1) then
                    nslow2 = 0
                end if

                ! test for convergence.
                if (delta <= xtol*xnorm .or. fnorm == zero) then
                    info = 1
                else if (fnorm <= ftol) then
                    info = 2 ! additional convergence criterion
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if
                ! tests for termination and stringent tolerances.
                if (nfev >= maxfev) then
                    info = 3
                end if
                if (p1*dmax1(p1*delta,pnorm) <= epsmch*xnorm) then
                    info = 4
                end if
                if (nslow2 == 5) then
                    info = 5
                end if
                if (nslow1 == 10) then
                    info = 6
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! criterion for recalculating jacobian approximation
                ! by forward differences.
                if (ncfail == 2) then
                    !go to 290
                    continue_inner = .false.
                    cycle
                end if

                ! calculate the rank one modification to the jacobian
                ! and update qtf if necessary.
                do j = 1,n
                    sum_val = zero
                    do i = 1,n
                        sum_val = sum_val + fjac(i,j)*wa4(i)
                    end do
                    wa2(j) = (sum_val - wa3(j))/pnorm
                    wa1(j) = diag(j)*((diag(j)*wa1(j))/pnorm)
                    if (ratio >= p0001) then
                        qtf(j) = sum_val
                    end if
                end do

                ! compute the qr factorization of the updated jacobian.
                call r1updt(n,n,r,lr,wa1,wa2,wa3,sing)
                call r1mpyq(n,n,fjac,n,wa2,wa3)
                call r1mpyq(1,n,qtf,1,wa2,wa3)

                ! end of the inner loop.
                jeval = .false.
                !        go to 180
                !290     continue
            end do ! inner loop

            ! end of the outer loop.
            !        go to 30

        end do ! outer loop
        !300     continue

    end if

    ! print iterates if required
    if (nprint > 0) then
        call print_completion("HYBRD", x, fvec, iter, nfev, info)
    end if

    end subroutine hybrd

    !     **********
    !
    !     subroutine hybrj1
    !
    !     The purpose of hybrj1 is to find a zero of a system of
    !     n nonlinear functions in n variables by a modification
    !     of the Powell hybrid method. This is done by using the
    !     more general nonlinear equation solver hybrj. The user
    !     must provide a subroutine which calculates the functions
    !     and the jacobian.  This is passed as a functor object.
    !
    !     the subroutine statement is
    !
    !       subroutine hybrj1(fcn,n,x,fvec,fjac,tol,info,wa,lwa)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the functions and the
    !         jacobian.  This functor object should be an extension of
    !         the abstract type multi_vfunctor_fdf (see function_types.f90)
    !         and contain the definitions for the evaluate and
    !         evaluate_jacobian subroutines.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !
    !         subroutine evaluate_jacobian(fcn,x,fjac)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:,:), intent(out) :: fjac
    !         end subroutine evaluate_jacobian
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         evaluate_jacobian calculates the jacobian at x and
    !         return this matrix in fjac.
    !         ---------
    !
    !       n is a positive integer input variable set to the number
    !         of functions and variables.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length n which contains
    !         the functions evaluated at the output x.
    !
    !       fjac is an output n by n array which contains the
    !         orthogonal matrix q produced by the qr factorization
    !         of the final approximate jacobian.
    !
    !       tol is a nonnegative input variable. termination occurs
    !         when the algorithm estimates that the relative error
    !         between x and the solution is at most tol.
    !
    !       info is an integer output variable. if the user has
    !         terminated execution, info is set to the (negative)
    !         value of iflag. see description of fcn. otherwise,
    !         info is set as follows.
    !
    !         info = 0   improper input parameters.
    !
    !         info = 1   algorithm estimates that the relative error
    !                    between x and the solution is at most xtol.
    !
    !         info = 2   function tolerance is less than default ftol.
    !
    !         info = 3   number of function evaluations has
    !                    reached 100*(n+1).
    !
    !         info = 4   tol is too small. no further improvement in
    !                    the approximate solution x is possible.
    !
    !         info = 5   iteration is not making good progress.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn%evaluate
    !
    !       njev is an integer output variable set to the number of
    !         calls to fcn%evaluate_jacobian
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... hybrj
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine hybrj1(fcn,n,x,fvec,fjac,tol,info,nfev,njev)
    integer, intent(in) :: n
    integer, intent(out) :: info,nfev,njev
    real(dp), intent(in) :: tol
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec
    real(dp), dimension(n,n), intent(out) :: fjac
    !external fcn
    class(multi_vfunctor_fdf), intent(in) :: fcn

    ! local variables
    integer :: j,lr,maxfev,mode,nprint
    !integer :: lwa
    real(dp) :: ftol,xtol, factor,one,zero
    !real(dp), allocatable, dimension(:) :: wa
    !real(dp), dimension((n*(n+13))/2) :: wa
    real(dp), dimension(n) :: diag
    real(dp), dimension( (n*(n+1))/2 ) :: r
    real(dp), dimension(n) :: qtf, wa1, wa2, wa3, wa4
    data factor,one,zero /1.0d2,1.0d0,0.0d0/

    info = 0

    ! check the input parameters for errors.
    if (n > 0 .and. tol >= zero) then

        ! allocate memory for working array
        !lwa = (n*(n + 13))/2
        !allocate( wa(lwa) )

        ! set other parameters
        maxfev = 100*(n + 1)
        xtol = tol
        ftol = 1.0d-10
        mode = 2
        do j = 1,n
            !wa(j) = one
            diag(j) = one
        end do
        nprint = 0
        lr = (n*(n + 1))/2

        ! call hybrj (less easy to use version)
        ! use working array to construct other array inputs/outputs
        !call hybrj(fcn,n,x,fvec,fjac,ftol,xtol,maxfev,wa(1),mode, &
        !    factor,nprint,info,nfev,njev,wa(6*n+1),lr,wa(n+1), &
        !    wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call hybrj(fcn,n,x,fvec,fjac,ftol,xtol,maxfev,diag,mode, &
            factor,nprint,info,nfev,njev,r,lr,qtf, &
            wa1,wa2,wa3,wa4)

        ! update info if necessary
        if (info == 6) then
            info = 5
        end if

    end if

    end subroutine hybrj1

    !
    ! Second easy to use version, but with more options
    !
    subroutine hybrj2(fcn,n,x,fvec,fjac,ftol,xtol,maxfev,factor,nprint,info,nfev,njev)
    integer, intent(in) :: n,maxfev,nprint
    integer, intent(out) :: info,nfev,njev
    real(dp), intent(in) :: ftol,xtol,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec
    real(dp), dimension(n,n), intent(out) :: fjac
    !external fcn
    class(multi_vfunctor_fdf), intent(in) :: fcn

    ! local variables
    integer :: j,lr,mode
    !integer :: lwa
    real(dp) :: one,zero
    !real(dp), allocatable, dimension(:) :: wa
    !real(dp), dimension((n*(n+13))/2) :: wa
    real(dp), dimension(n) :: diag
    real(dp), dimension( (n*(n+1))/2 ) :: r
    real(dp), dimension(n) :: qtf, wa1, wa2, wa3, wa4
    data one,zero /1.0d0,0.0d0/

    info = 0

    ! check the input parameters for errors.
    if (n > 0 .and. ftol >= zero .and. xtol >= zero) then

        ! allocate memory for working array
        !lwa = (n*(n + 13))/2
        !allocate( wa(lwa) )

        ! set other parameters
        mode = 2
        do j = 1,n
            !wa(j) = one
            diag(j) = one
        end do
        lr = (n*(n + 1))/2

        ! call hybrj (less easy to use version)
        ! use working array to construct other array inputs/outputs
        !call hybrj(fcn,n,x,fvec,fjac,ftol,xtol,maxfev,wa(1),mode, &
        !    factor,nprint,info,nfev,njev,wa(6*n+1),lr,wa(n+1), &
        !    wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call hybrj(fcn,n,x,fvec,fjac,ftol,xtol,maxfev,diag,mode, &
            factor,nprint,info,nfev,njev,r,lr,qtf, &
            wa1,wa2,wa3,wa4)

        ! update info if necessary
        if (info == 6) then
            info = 5
        end if

    end if

    end subroutine hybrj2

    !     **********
    !
    !     subroutine hybrj
    !
    !     The purpose of hybrj is to find a zero of a system of
    !     n nonlinear functions in n variables by a modification
    !     of the Powell hybrid method. the user must provide a
    !     subroutine which calculates the functions and the jacobian.
    !
    !     The subroutine statement is
    !
    !       subroutine hybrj(fcn,n,x,fvec,fjac,tolx,maxfev,diag,
    !                        mode,factor,nprint,info,nfev,njev,r,lr,qtf,
    !                        wa1,wa2,wa3,wa4)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the functions and the
    !         jacobian.  This functor object should be an extension of
    !         the abstract type multi_vfunctor_fdf (see function_types.f90)
    !         and contain the definitions for the evaluate and
    !         evaluate_jacobian subroutines.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !
    !         subroutine evaluate_jacobian(fcn,x,fjac)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:,:), intent(out) :: fjac
    !         end subroutine evaluate_jacobian
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         evaluate_jacobian calculates the jacobian at x and
    !         return this matrix in fjac.
    !         ---------
    !
    !       n is a positive integer input variable set to the number
    !         of functions and variables.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length n which contains
    !         the functions evaluated at the output x.
    !
    !       fjac is an output n by n array which contains the
    !         orthogonal matrix q produced by the qr factorization
    !         of the final approximate jacobian.
    !
    !       tolx is a nonnegative input variable. termination
    !         occurs when the relative error between two consecutive
    !         iterates is at most xtol.
    !
    !       maxfev is a positive integer input variable. termination
    !         occurs when the number of calls to fcn with iflag = 1
    !         has reached maxfev.
    !
    !       diag is an array of length n. if mode = 1 (see
    !         below), diag is internally set. if mode = 2, diag
    !         must contain positive entries that serve as
    !         multiplicative scale factors for the variables.
    !
    !       mode is an integer input variable. if mode = 1, the
    !         variables will be scaled internally. if mode = 2,
    !         the scaling is specified by the input diag. other
    !         values of mode are equivalent to mode = 1.
    !
    !       factor is a positive input variable used in determining the
    !         initial step bound. this bound is set to the product of
    !         factor and the euclidean norm of diag*x if nonzero, or else
    !         to factor itself. in most cases factor should lie in the
    !         interval (.1,100.). 100. is a generally recommended value.
    !
    !       nprint is an integer input variable that enables controlled
    !         printing of iterates if it is positive. in this case,
    !         fcn is called with iflag = 0 at the beginning of the first
    !         iteration and every nprint iterations thereafter and
    !         immediately prior to return, with x and fvec available
    !         for printing. fvec and fjac should not be altered.
    !         if nprint is not positive, no special calls of fcn
    !         with iflag = 0 are made.
    !
    !       info is an integer output variable. if the user has
    !         terminated execution, info is set to the (negative)
    !         value of iflag. see description of fcn. otherwise,
    !         info is set as follows.
    !
    !         info = 0   improper input parameters.
    !
    !         info = 1   relative error between two consecutive iterates
    !                    is at most xtol.
    !
    !         info = 2   function tolerance is less than default ftol.
    !
    !         info = 3   number of calls to fcn with iflag = 1 has
    !                    reached maxfev.
    !
    !         info = 4   xtol is too small. no further improvement in
    !                    the approximate solution x is possible.
    !
    !         info = 5   iteration is not making good progress, as
    !                    measured by the improvement from the last
    !                    five jacobian evaluations.
    !
    !         info = 6   iteration is not making good progress, as
    !                    measured by the improvement from the last
    !                    ten iterations.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn%evaluate
    !
    !       njev is an integer output variable set to the number of
    !         calls to fcn%evaluate_jacobian
    !
    !       r is an output array of length lr which contains the
    !         upper triangular matrix produced by the qr factorization
    !         of the final approximate jacobian, stored rowwise.
    !
    !       lr is a positive integer input variable not less than
    !         (n*(n+1))/2.
    !
    !       qtf is an output array of length n which contains
    !         the vector (q transpose)*fvec.
    !
    !       wa1, wa2, wa3, and wa4 are work arrays of length n.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... dogleg,dpmpar,enorm,
    !                            qform,qrfac,r1mpyq,r1updt
    !
    !       fortran-supplied ... dabs,dmax1,dmin1,mod
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine hybrj(fcn,n,x,fvec,fjac,ftol,xtol,maxfev,diag,mode,&
    factor,nprint,info,nfev,njev,r,lr,qtf,wa1,wa2,wa3,wa4)
    integer, intent(in) :: n,maxfev,mode,nprint,lr
    integer, intent(out) :: info,nfev,njev
    real(dp), intent(in) :: ftol,xtol, factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(n), intent(out) :: fvec
    real(dp), dimension(n,n), intent(out) :: fjac
    real(dp), dimension(n), intent(inout) :: diag
    real(dp), dimension(lr), intent(out) :: r
    real(dp), dimension(n), intent(out) :: qtf
    real(dp), dimension(n), intent(inout) :: wa1,wa2,wa3,wa4
    !external fcn
    class(multi_vfunctor_fdf), intent(in) :: fcn

    ! local variables
    integer :: i,iter,j,jm1,l,ncfail,ncsuc,nslow1,nslow2
    integer :: iwa(1)
    logical :: jeval,sing
    real(dp) :: actred,delta,epsmch,fnorm,fnorm1,one,pnorm
    real(dp) :: prered,p1,p5,p001,p0001,ratio,sum_val,temp,xnorm
    real(dp) :: zero

    logical :: bad_inputs
    logical :: continue_outer, continue_inner

    data one,p1,p5,p001,p0001,zero /1.0d0,1.0d-1,5.0d-1,1.0d-3,1.0d-4,0.0d0/

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    info = 0
    nfev = 0
    njev = 0

    ! check the input parameters for errors.
    bad_inputs = (n <= 0 .or. xtol < zero .or. maxfev <= 0 .or. factor <= zero  .or. lr < (n*(n + 1))/2)
    if ( .not. bad_inputs ) then
        ! check diag
        if (mode == 2) then
            bad_inputs = any(diag <= zero)
        end if
    end if

    if (.not. bad_inputs) then
        ! evaluate the function at the starting point
        ! and calculate its norm.
        !iflag = 1
        !call fcn(n,x,fvec,fjac,iflag)
        call fcn%evaluate(x, fvec)
        nfev = 1
        fnorm = enorm(n,fvec)

        ! initialize iteration counter and monitors.
        iter = 1
        ncsuc = 0
        ncfail = 0
        nslow1 = 0
        nslow2 = 0

        ! beginning of the outer loop.
        !30      continue
        continue_outer = .true.
        do while (continue_outer)

            jeval = .true.
            ! calculate the jacobian matrix.
            !iflag = 2
            !call fcn(n,x,fvec,fjac,iflag)
            call fcn%evaluate_jacobian(x,fjac)
            njev = njev + 1

            ! compute the qr factorization of the jacobian.
            call qrfac(n,n,fjac,n,.false.,iwa,1,wa1,wa2,wa3)

            ! on the first iteration and if mode is 1, scale according
            ! to the norms of the columns of the initial jacobian.
            if (iter == 1) then

                if (mode /= 2) then
                    do j = 1, n
                        diag(j) = wa2(j)
                        if (wa2(j) == zero) diag(j) = one
                    end do
                end if

                ! on the first iteration, calculate the norm of the scaled x
                ! and initialize the step bound delta.
                do j = 1,n
                    wa3(j) = diag(j)*x(j)
                end do
                xnorm = enorm(n,wa3)
                delta = factor*xnorm
                if (delta == zero) then
                    delta = factor
                end if
            end if

            ! form (q transpose)*fvec and store in qtf.
            do i = 1,n
                qtf(i) = fvec(i)
            end do
            do j = 1,n
                if (fjac(j,j) /= zero) then
                    sum_val = zero
                    do i = j,n
                        sum_val = sum_val + fjac(i,j)*qtf(i)
                    end do
                    temp = -sum_val/fjac(j,j)
                    do i = j,n
                        qtf(i) = qtf(i) + fjac(i,j)*temp
                    end do
                end if
            end do

            ! copy the triangular factor of the qr factorization into r.
            sing = .false.
            do j = 1,n
                l = j
                jm1 = j - 1
                if (jm1 >= 1) then
                    do i = 1,jm1
                        r(l) = fjac(i,j)
                        l = l + n - i
                    end do
                end if
                r(l) = wa1(j)
                if (wa1(j) == zero) sing = .true.
            end do

            ! accumulate the orthogonal factor in fjac.
            call qform(n,n,fjac,n,wa1)

            ! rescale if necessary.
            if (mode /= 2) then
                do j = 1,n
                    diag(j) = dmax1(diag(j),wa2(j))
                end do
            end if

            ! beginning of the inner loop.
            !180     continue
            continue_inner = .true.
            do while (continue_inner)

                ! if requested, call fcn to enable printing of iterates.
                if (nprint > 0) then
                    if (mod(iter-1,nprint) == 0) then
                        call print_iterates(x,fvec,iter,nfev)
                    end if
                end if

                ! determine the direction p.
                call dogleg(n,r,lr,diag,qtf,delta,wa1,wa2,wa3)

                ! store the direction p and x + p. calculate the norm of p.
                do j = 1,n
                    wa1(j) = -wa1(j)
                    wa2(j) = x(j) + wa1(j)
                    wa3(j) = diag(j)*wa1(j)
                end do
                pnorm = enorm(n,wa3)

                ! on the first iteration, adjust the initial step bound.
                if (iter == 1) then
                    delta = dmin1(delta,pnorm)
                end if

                ! evaluate the function at x + p and calculate its norm.
                !iflag = 1
                !call fcn(n,wa2,wa4,fjac,iflag)
                call fcn%evaluate(wa2,wa4)
                nfev = nfev + 1
                fnorm1 = enorm(n,wa4)

                ! compute the scaled actual reduction.
                actred = -one
                if (fnorm1 < fnorm) then
                    actred = one - (fnorm1/fnorm)**2
                end if

                ! compute the scaled predicted reduction.
                l = 1
                do i = 1,n
                    sum_val = zero
                    do j = i,n
                        sum_val = sum_val + r(l)*wa1(j)
                        l = l + 1
                    end do
                    wa3(i) = qtf(i) + sum_val
                end do
                temp = enorm(n,wa3)
                prered = zero
                if (temp < fnorm) then
                    prered = one - (temp/fnorm)**2
                end if

                ! compute the ratio of the actual to the predicted
                ! reduction.
                ratio = zero
                if (prered > zero) then
                    ratio = actred/prered
                end if

                ! update the step bound.
                if (ratio >= p1) then
                    ncfail = 0
                    ncsuc = ncsuc + 1
                    if (ratio >= p5 .or. ncsuc > 1) then
                        delta = dmax1(delta,pnorm/p5)
                    end if
                    if (dabs(ratio-one) <= p1) then
                        delta = pnorm/p5
                    end if
                else
                    ncsuc = 0
                    ncfail = ncfail + 1
                    delta = p5*delta
                end if

                ! test for successful iteration.
                if (ratio >= p0001) then
                    ! successful iteration. update x, fvec, and their norms.
                    do j = 1,n
                        x(j) = wa2(j)
                        wa2(j) = diag(j)*x(j)
                        fvec(j) = wa4(j)
                    end do
                    xnorm = enorm(n,wa2)
                    fnorm = fnorm1
                    iter = iter + 1
                end if

                ! determine the progress of the iteration.
                nslow1 = nslow1 + 1
                if (actred >= p001) then
                    nslow1 = 0
                end if
                if (jeval) then
                    nslow2 = nslow2 + 1
                end if
                if (actred >= p1) then
                    nslow2 = 0
                end if

                ! test for convergence.
                if (delta <= xtol*xnorm .or. fnorm == zero) then
                    info = 1
                else if (fnorm <= ftol) then
                    info = 2 ! additional convergence criterion
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! tests for termination and stringent tolerances.
                if (nfev >= maxfev) then
                    info = 3
                end if
                if (p1*dmax1(p1*delta,pnorm) <= epsmch*xnorm) then
                    info = 4
                end if
                if (nslow2 == 5) then
                    info = 5
                end if
                if (nslow1 == 10) then
                    info = 6
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! criterion for recalculating jacobian.
                if (ncfail == 2) then
                    !go to 290
                    continue_inner = .false.
                    cycle
                end if

                ! calculate the rank one modification to the jacobian
                ! and update qtf if necessary.
                do j = 1,n
                    sum_val = zero
                    do i = 1,n
                        sum_val = sum_val + fjac(i,j)*wa4(i)
                    end do
                    wa2(j) = (sum_val - wa3(j))/pnorm
                    wa1(j) = diag(j)*((diag(j)*wa1(j))/pnorm)
                    if (ratio >= p0001) then
                        qtf(j) = sum_val
                    end if
                end do

                ! compute the qr factorization of the updated jacobian.
                call r1updt(n,n,r,lr,wa1,wa2,wa3,sing)
                call r1mpyq(n,n,fjac,n,wa2,wa3)
                call r1mpyq(1,n,qtf,1,wa2,wa3)

                ! end of the inner loop.
                jeval = .false.
                !go to 180
            end do

            !290     continue

            ! end of the outer loop.
            !go to 30
        end do

    end if

    !300 continue

    if (nprint > 0) then
        call print_completion("HYBRJ", x, fvec, iter, nfev, info)
    end if

        end subroutine hybrj

    !     **********
    !
    !     subroutine lmdif1
    !
    !     The purpose of lmdif1 is to minimize the sum of the squares of
    !     m nonlinear functions in n variables by a modification of the
    !     levenberg-marquardt algorithm. This is done by using the more
    !     general least-squares solver lmdif. The user must provide a
    !     subroutine which calculates the functions. The jacobian is
    !     then calculated by a forward-difference approximation.
    !
    !     The subroutine statement is
    !
    !       subroutine lmdif1(fcn,m,n,x,fvec,tol,info)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the function.
    !         This functor object should be an extension of
    !         the abstract type multi_vfunctor (see function_types.f90)
    !         and contain the definition for the evaluate
    !         subroutine.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         ---------
    !
    !       m is a positive integer input variable set to the number
    !         of functions.
    !
    !       n is a positive integer input variable set to the number
    !         of variables. n must not exceed m.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length m which contains
    !         the functions evaluated at the output x.
    !
    !       tol is a nonnegative input variable. termination occurs
    !         when the algorithm estimates either that the relative
    !         error in the sum of squares is at most tol or that
    !         the relative error between x and the solution is at
    !         most tol.
    !
    !       info is an integer output variable. 
    !         info is set as follows.
    !
    !         info = 0  improper input parameters.
    !
    !         info = 1  algorithm estimates that the relative error
    !                   in the sum of squares is at most tol.
    !
    !         info = 2  algorithm estimates that the relative error
    !                   between x and the solution is at most tol.
    !
    !         info = 3  conditions for info = 1 and info = 2 both hold.
    !
    !         info = 4  fvec is orthogonal to the columns of the
    !                   jacobian to machine precision.
    !
    !         info = 5  number of calls to fcn has reached or
    !                   exceeded 200*(n+1).
    !
    !         info = 6  tol is too small. no further reduction in
    !                   the sum of squares is possible.
    !
    !         info = 7  tol is too small. no further improvement in
    !                   the approximate solution x is possible.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... lmdif
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine lmdif1(fcn,m,n,x,fvec,tol,info,nfev)
    integer, intent(in) :: m,n
    integer, intent(out) :: info, nfev
    real(dp), intent(in) :: tol
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(m), intent(out) :: fvec
    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: maxfev,mode,nprint
    !integer :: mp5n
    !integer :: lwa
    !integer, allocatable, dimension(:) :: iwa
    integer, dimension(n) :: iwa
    real(dp) :: epsfcn,factor,ftol,gtol,xtol,zero
    !real(dp), allocatable, dimension(:) :: wa
    !real(dp), dimension(m*n+5*n+m) :: wa
    real(dp), dimension(n) :: diag
    real(dp), dimension(m,n) :: fjac
    real(dp), dimension(n) :: qtf
    real(dp), dimension(n) :: wa1, wa2, wa3
    real(dp), dimension(m) :: wa4
    data factor,zero /1.0d2,0.0d0/

    info = 0

    ! check the input parameters for errors.
    if (n > 0 .and. m >= n .and. tol >= zero) then

        !lwa = m*n+5*n+m
        !allocate( iwa(n), wa(lwa) )

        ! set parameters
        maxfev = 200*(n + 1)
        ftol = tol
        xtol = tol
        gtol = zero
        epsfcn = zero
        mode = 1
        nprint = 0
        !mp5n = m + 5*n

        ! call lmdif.
        ! set arrays using wa
        !call lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn,wa(1), &
        !    mode,factor,nprint,info,nfev,wa(mp5n+1),m,iwa, &
        !    wa(n+1),wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn,diag, &
            mode,factor,nprint,info,nfev,fjac,m,iwa, &
            qtf,wa1,wa2,wa3,wa4)
        if (info == 8) then
            info = 4
        end if

    end if


    end subroutine lmdif1

    !
    ! Second easy to use version, but with more options
    !
    subroutine lmdif2(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn,factor,nprint,info,nfev)
    integer, intent(in) :: m,n,maxfev,nprint
    integer, intent(out) :: info, nfev
    real(dp), intent(in) :: ftol,xtol,gtol,epsfcn,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(m), intent(out) :: fvec
    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: mode
    !integer :: mp5n
    !integer :: lwa
    !integer, allocatable, dimension(:) :: iwa
    integer, dimension(n) :: iwa
    real(dp) :: zero
    !real(dp), allocatable, dimension(:) :: wa
    !real(dp), dimension(m*n+5*n+m) :: wa
    real(dp), dimension(n) :: diag
    real(dp), dimension(m,n) :: fjac
    real(dp), dimension(n) :: qtf
    real(dp), dimension(n) :: wa1, wa2, wa3
    real(dp), dimension(m) :: wa4
    data zero /0.0d0/

    info = 0

    ! check the input parameters for errors.
    if (n > 0 .and. m >= n .and. xtol >= zero .and. ftol >= zero .and. gtol >= zero) then

        !lwa = m*n+5*n+m
        !allocate( iwa(n), wa(lwa) )

        ! set parameters
        mode = 1
        !mp5n = m + 5*n

        ! call lmdif
        ! set arrays using wa
        !call lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn,wa(1), &
        !    mode,factor,nprint,info,nfev,wa(mp5n+1),m,iwa, &
        !    wa(n+1),wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn,diag, &
            mode,factor,nprint,info,nfev,fjac,m,iwa, &
            qtf,wa1,wa2,wa3,wa4)
        if (info == 8) then
            info = 4
        end if

    end if


    end subroutine lmdif2

    !     **********
    !
    !     subroutine lmdif
    !
    !     The purpose of lmdif is to minimize the sum of the squares of
    !     m nonlinear functions in n variables by a modification of
    !     the levenberg-marquardt algorithm. The user must provide a
    !     subroutine which calculates the functions. The jacobian is
    !     then calculated by a forward-difference approximation.
    !
    !     The subroutine statement is
    !
    !       subroutine lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn,
    !                        diag,mode,factor,nprint,info,nfev,fjac,
    !                        ldfjac,ipvt,qtf,wa1,wa2,wa3,wa4)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the function.
    !         This functor object should be an extension of
    !         the abstract type multi_vfunctor (see function_types.f90)
    !         and contain the definition for the evaluate
    !         subroutine.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         ---------
    !
    !       m is a positive integer input variable set to the number
    !         of functions.
    !
    !       n is a positive integer input variable set to the number
    !         of variables. n must not exceed m.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length m which contains
    !         the functions evaluated at the output x.
    !
    !       ftol is a nonnegative input variable. Termination
    !         occurs when both the actual and predicted relative
    !         reductions in the sum of squares are at most ftol.
    !         therefore, ftol measures the relative error desired
    !         in the sum of squares.
    !
    !       xtol is a nonnegative input variable. Termination
    !         occurs when the relative error between two consecutive
    !         iterates is at most xtol. Therefore, xtol measures the
    !         relative error desired in the approximate solution.
    !
    !       gtol is a nonnegative input variable. Termination
    !         occurs when the cosine of the angle between fvec and
    !         any column of the jacobian is at most gtol in absolute
    !         value. Therefore, gtol measures the orthogonality
    !         desired between the function vector and the columns
    !         of the jacobian.
    !
    !       maxfev is a positive integer input variable. termination
    !         occurs when the number of calls to fcn is at least
    !         maxfev by the end of an iteration.
    !
    !       epsfcn is an input variable used in determining a suitable
    !         step length for the forward-difference approximation. This
    !         approximation assumes that the relative errors in the
    !         functions are of the order of epsfcn. If epsfcn is less
    !         than the machine precision, it is assumed that the relative
    !         errors in the functions are of the order of the machine
    !         precision.
    !
    !       diag is an array of length n. If mode = 1 (see
    !         below), diag is internally set. If mode = 2, diag
    !         must contain positive entries that serve as
    !         multiplicative scale factors for the variables.
    !
    !       mode is an integer input variable. If mode = 1, the
    !         variables will be scaled internally. If mode = 2,
    !         the scaling is specified by the input diag. other
    !         values of mode are equivalent to mode = 1.
    !
    !       factor is a positive input variable used in determining the
    !         initial step bound. this bound is set to the product of
    !         factor and the euclidean norm of diag*x if nonzero, or else
    !         to factor itself. in most cases factor should lie in the
    !         interval (.1,100.). 100. is a generally recommended value.
    !
    !       nprint is an integer input variable that enables controlled
    !         printing of iterates if it is positive. 
    !
    !       info is an integer output variable.
    !         info is set as follows.
    !
    !         info = 0  improper input parameters.
    !
    !         info = 1  both actual and predicted relative reductions
    !                   in the sum of squares are at most ftol.
    !
    !         info = 2  relative error between two consecutive iterates
    !                   is at most xtol.
    !
    !         info = 3  conditions for info = 1 and info = 2 both hold.
    !
    !         info = 4  the cosine of the angle between fvec and any
    !                   column of the jacobian is at most gtol in
    !                   absolute value.
    !
    !         info = 5  number of calls to fcn has reached or
    !                   exceeded maxfev.
    !
    !         info = 6  ftol is too small. no further reduction in
    !                   the sum of squares is possible.
    !
    !         info = 7  xtol is too small. no further improvement in
    !                   the approximate solution x is possible.
    !
    !         info = 8  gtol is too small. fvec is orthogonal to the
    !                   columns of the jacobian to machine precision.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn.
    !
    !       fjac is an output m by n array. the upper n by n submatrix
    !         of fjac contains an upper triangular matrix r with
    !         diagonal elements of nonincreasing magnitude such that
    !
    !                t     t           t
    !               p *(jac *jac)*p = r *r,
    !
    !         where p is a permutation matrix and jac is the final
    !         calculated jacobian. column j of p is column ipvt(j)
    !         (see below) of the identity matrix. the lower trapezoidal
    !         part of fjac contains information generated during
    !         the computation of r.
    !
    !       ldfjac is a positive integer input variable not less than m
    !         which specifies the leading dimension of the array fjac.
    !
    !       ipvt is an integer output array of length n. ipvt
    !         defines a permutation matrix p such that jac*p = q*r,
    !         where jac is the final calculated jacobian, q is
    !         orthogonal (not stored), and r is upper triangular
    !         with diagonal elements of nonincreasing magnitude.
    !         column j of p is column ipvt(j) of the identity matrix.
    !
    !       qtf is an output array of length n which contains
    !         the first n elements of the vector (q transpose)*fvec.
    !
    !       wa1, wa2, and wa3 are work arrays of length n.
    !
    !       wa4 is a work array of length m.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... dpmpar,enorm,fdjac2,lmpar,qrfac
    !
    !       fortran-supplied ... dabs,dmax1,dmin1,dsqrt,mod
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn, &
    diag,mode,factor,nprint,info,nfev,fjac,ldfjac,&
    ipvt,qtf,wa1,wa2,wa3,wa4)
    integer, intent(in) :: m,n,maxfev,mode,nprint,ldfjac
    integer, intent(out) :: info,nfev
    integer, dimension(n), intent(out) :: ipvt
    real(dp), intent(in) :: ftol,xtol,gtol,epsfcn,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(m), intent(out) :: fvec
    real(dp), dimension(n), intent(inout) :: diag
    real(dp), dimension(ldfjac,n), intent(out) :: fjac
    real(dp), dimension(n), intent(out) :: qtf
    real(dp), dimension(n), intent(inout) :: wa1, wa2, wa3
    real(dp), dimension(m), intent(inout) :: wa4
    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: i,iflag,iter,j,l
    real(dp) :: actred,delta,dirder,epsmch,fnorm,fnorm1,gnorm
    real(dp) :: one,par,pnorm,prered,p1,p5,p25,p75,p0001,ratio
    real(dp) :: sum_val,temp,temp1,temp2,xnorm,zero

    logical :: bad_inputs
    logical :: continue_outer, continue_inner

    data one,p1,p5,p25,p75,p0001,zero /1.0d0,1.0d-1,5.0d-1,2.5d-1,7.5d-1,1.0d-4,0.0d0/

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    info = 0
    iflag = 0
    nfev = 0

    ! check the input parameters for errors.
    bad_inputs = (n <= 0 .or. m < n .or. ldfjac < m &
        .or. ftol < zero .or. xtol < zero .or. gtol < zero &
        .or. maxfev <= 0 .or. factor <= zero)

    if (.not. bad_inputs) then
        if (mode == 2) then
            bad_inputs = any(diag <= zero)
        end if
    end if

    if (.not. bad_inputs) then

        ! evaluate the function at the starting point
        ! and calculate its norm
        !iflag = 1
        !call fcn(m,n,x,fvec,iflag)
        call fcn%evaluate(x,fvec)
        nfev = 1
        fnorm = enorm(m,fvec)

        ! initialize levenberg-marquardt parameter and iteration counter.
        par = zero
        iter = 1

        ! beginning of the outer loop.
        ! 30      continue
        continue_outer = .true.
        do while (continue_outer)

            ! calculate the jacobian matrix.
            iflag = 2
            call fdjac2(fcn,m,n,x,fvec,fjac,ldfjac,epsfcn,wa4)
            nfev = nfev + n

            ! if requested, print iterates
            if (nprint > 0) then
                if (mod(iter-1,nprint) == 0) then
                    call print_iterates(x,fvec,iter,nfev)
                end if
            end if

            ! compute the qr factorization of the jacobian.
            call qrfac(m,n,fjac,ldfjac,.true.,ipvt,n,wa1,wa2,wa3)

            ! on the first iteration and if mode is 1, scale according
            ! to the norms of the columns of the initial jacobian.
            if (iter == 1) then
                if (mode /= 2)  then
                    do j = 1,n
                        diag(j) = wa2(j)
                        if (wa2(j) == zero) then
                            diag(j) = one
                        end if
                    end do
                end if

                ! on the first iteration, calculate the norm of the scaled x
                ! and initialize the step bound delta.
                do j = 1,n
                    wa3(j) = diag(j)*x(j)
                end do
                xnorm = enorm(n,wa3)
                delta = factor*xnorm
                if (delta == zero) then
                    delta = factor
                end if
            end if

            ! form (q transpose)*fvec and store the first n components in qtf.
            do i = 1,m
                wa4(i) = fvec(i)
            end do
            do j = 1,n
                if (fjac(j,j) /= zero) then
                    sum_val = zero
                    do i = j,m
                        sum_val = sum_val + fjac(i,j)*wa4(i)
                    end do
                    temp = -sum_val/fjac(j,j)
                    do i = j,m
                        wa4(i) = wa4(i) + fjac(i,j)*temp
                    end do
                end if
                fjac(j,j) = wa1(j)
                qtf(j) = wa4(j)
            end do

            ! compute the norm of the scaled gradient.
            gnorm = zero
            if (fnorm /= zero) then
                do j = 1,n
                    l = ipvt(j)
                    if (wa2(l) /= zero) then
                        sum_val = zero
                        do i = 1,j
                            sum_val = sum_val + fjac(i,j)*(qtf(i)/fnorm)
                        end do
                        gnorm = dmax1(gnorm,dabs(sum_val/wa2(l)))
                    end if
                end do
            end if

            ! test for convergence of the gradient norm.
            if (gnorm <= gtol) then
                info = 4
            end if
            if (info /= 0) then
                !go to 300
                continue_outer = .false.
                continue_inner = .false.
                cycle
            end if

            ! rescale if necessary.
            if (mode /= 2)  then
                do j = 1,n
                    diag(j) = dmax1(diag(j),wa2(j))
                end do
            end if

            ! beginning of the inner loop.
            !200     continue
            continue_inner = .true.
            do while (continue_inner)

                ! determine the levenberg-marquardt parameter.
                call lmpar(n,fjac,ldfjac,ipvt,diag,qtf,delta,par,wa1,wa2,wa3,wa4)

                ! store the direction p and x + p. calculate the norm of p.
                do j = 1,n
                    wa1(j) = -wa1(j)
                    wa2(j) = x(j) + wa1(j)
                    wa3(j) = diag(j)*wa1(j)
                end do
                pnorm = enorm(n,wa3)

                ! on the first iteration, adjust the initial step bound.
                if (iter == 1) then
                    delta = dmin1(delta,pnorm)
                end if

                ! evaluate the function at x + p and calculate its norm.
                !iflag = 1
                !call fcn(m,n,wa2,wa4)
                call fcn%evaluate(wa2,wa4)
                nfev = nfev + 1
                fnorm1 = enorm(m,wa4)

                ! compute the scaled actual reduction.
                actred = -one
                if (p1*fnorm1 < fnorm) then
                    actred = one - (fnorm1/fnorm)**2
                end if

                ! compute the scaled predicted reduction and
                ! the scaled directional derivative.
                do j = 1,n
                    wa3(j) = zero
                    l = ipvt(j)
                    temp = wa1(l)
                    do i = 1,j
                        wa3(i) = wa3(i) + fjac(i,j)*temp
                    end do
                end do
                temp1 = enorm(n,wa3)/fnorm
                temp2 = (dsqrt(par)*pnorm)/fnorm
                prered = temp1**2 + temp2**2/p5
                dirder = -(temp1**2 + temp2**2)

                ! compute the ratio of the actual to the predicted
                ! reduction.
                ratio = zero
                if (prered /= zero) then
                    ratio = actred/prered
                end if

                ! update the step bound.
                if (ratio <= p25) then
                    if (actred >= zero) then
                        temp = p5
                    else
                        temp = p5*dirder/(dirder + p5*actred)
                    end if
                    if (p1*fnorm1 >= fnorm .or. temp < p1) then
                        temp = p1
                    end if
                    delta = temp*dmin1(delta,pnorm/p1)
                    par = par/temp
                else if(par == zero .or. ratio >= p75) then
                    delta = pnorm/p5
                    par = p5*par
                end if

                ! test for successful iteration.
                if (ratio >= p0001) then
                    ! successful iteration. update x, fvec, and their norms.
                    do j = 1,n
                        x(j) = wa2(j)
                        wa2(j) = diag(j)*x(j)
                    end do
                    do i = 1,m
                        fvec(i) = wa4(i)
                    end do
                    xnorm = enorm(n,wa2)
                    fnorm = fnorm1
                    iter = iter + 1
                end if

                ! tests for convergence.
                if (dabs(actred) <= ftol .and. prered <= ftol .and. p5*ratio <= one) then
                    info = 1
                end if
                if (delta <= xtol*xnorm) then
                    info = 2
                end if
                if (dabs(actred) <= ftol .and. prered <= ftol .and. p5*ratio <= one .and. info == 2) then
                    info = 3
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! tests for termination and stringent tolerances.
                if (nfev >= maxfev) then
                    info = 5
                end if
                if (dabs(actred) <= epsmch .and. prered <= epsmch .and. p5*ratio <= one) then
                    info = 6
                end if
                if (delta <= epsmch*xnorm) then
                    info = 7
                end if
                if (gnorm <= epsmch) then
                    info = 8
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! end of the inner loop. repeat if iteration unsuccessful.
                !if (ratio < p0001) then
                !    go to 200
                !end if
                continue_inner = (ratio < p0001)

            end do

            ! end of the outer loop.
            ! go to 30
        end do

    end if

    !300 continue

    ! termination, either normal or user imposed.
    if (nprint > 0) then
        call print_completion("LMDIF", x, fvec, iter, nfev, info)
    end if

    end subroutine lmdif

    !     **********
    !
    !     subroutine lmder1
    !
    !     The purpose of lmder1 is to minimize the sum of the squares of
    !     m nonlinear functions in n variables by a modification of the
    !     levenberg-marquardt algorithm. This is done by using the more
    !     general least-squares solver lmder. The user must provide a
    !     subroutine which calculates the functions and the jacobian.
    !
    !     The subroutine statement is
    !
    !       subroutine lmder1(fcn,m,n,x,fvec,fjac,tol,info,nfev,njev)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the functions and the
    !         jacobian.  This functor object should be an extension of
    !         the abstract type multi_vfunctor_fdf (see function_types.f90)
    !         and contain the definitions for the evaluate and
    !         evaluate_jacobian subroutines.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !
    !         subroutine evaluate_jacobian(fcn,x,fjac)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:,:), intent(out) :: fjac
    !         end subroutine evaluate_jacobian
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         evaluate_jacobian calculates the jacobian at x and
    !         return this matrix in fjac.
    !         ---------
    !
    !       m is a positive integer input variable set to the number
    !         of functions.
    !
    !       n is a positive integer input variable set to the number
    !         of variables. n must not exceed m.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length m which contains
    !         the functions evaluated at the output x.
    !
    !       fjac is an output m by n array. the upper n by n submatrix
    !         of fjac contains an upper triangular matrix r with
    !         diagonal elements of nonincreasing magnitude such that
    !
    !                t     t           t
    !               p *(jac *jac)*p = r *r,
    !
    !         where p is a permutation matrix and jac is the final
    !         calculated jacobian. column j of p is column ipvt(j)
    !         (see below) of the identity matrix. the lower trapezoidal
    !         part of fjac contains information generated during
    !         the computation of r.
    !
    !       tol is a nonnegative input variable. termination occurs
    !         when the algorithm estimates either that the relative
    !         error in the sum of squares is at most tol or that
    !         the relative error between x and the solution is at
    !         most tol.
    !
    !       info is an integer output variable. if the user has
    !         terminated execution, info is set to the (negative)
    !         value of iflag. see description of fcn. otherwise,
    !         info is set as follows.
    !
    !         info = 0  improper input parameters.
    !
    !         info = 1  algorithm estimates that the relative error
    !                   in the sum of squares is at most tol.
    !
    !         info = 2  algorithm estimates that the relative error
    !                   between x and the solution is at most tol.
    !
    !         info = 3  conditions for info = 1 and info = 2 both hold.
    !
    !         info = 4  fvec is orthogonal to the columns of the
    !                   jacobian to machine precision.
    !
    !         info = 5  number of calls to fcn with iflag = 1 has
    !                   reached 100*(n+1).
    !
    !         info = 6  tol is too small. no further reduction in
    !                   the sum of squares is possible.
    !
    !         info = 7  tol is too small. no further improvement in
    !                   the approximate solution x is possible.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn%evaluate
    !
    !       njev is an integer output variable set to the number of
    !         calls to fcn%evaluate_jacobian
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... lmder
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine lmder1(fcn,m,n,x,fvec,fjac,tol,info,nfev,njev)
    integer, intent(in) :: m,n
    integer, intent(out) :: info,nfev,njev
    real(dp), intent(in) :: tol
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(m), intent(out) :: fvec
    real(dp), dimension(m,n), intent(out) :: fjac
    !external fcn
    class(multi_vfunctor_fdf), intent(in) :: fcn

    ! local variables
    integer :: maxfev,mode,nprint
    !integer :: lwa
    real(dp) factor,ftol,gtol,xtol,zero
    !real(dp), allocatable, dimension(:) :: wa
    !integer, allocatable, dimension(:) :: ipvt
    !real(dp), dimension(5*n+m) :: wa
    real(dp), dimension(n) :: diag, qtf, wa1, wa2, wa3
    real(dp), dimension(m) :: wa4
    integer, dimension(n) :: ipvt
    data factor,zero /1.0d2,0.0d0/

    info = 0

    ! check the input parameters for errors.
    if (n > 0 .and. m >= n .and. tol >= zero) then

        ! allocate needed arrays
        !lwa = 5*n + m
        !allocate( ipvt(n), wa(lwa) )

        ! set parameters
        maxfev = 100*(n + 1)
        ftol = tol
        xtol = tol
        gtol = zero
        mode = 1
        nprint = 0

        ! call lmder.
        ! use wa to construct required arrays
        !call lmder(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol,maxfev, &
        !    wa(1),mode,factor,nprint,info,nfev,njev,ipvt,wa(n+1),&
        !    wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call lmder(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol,maxfev, &
            diag,mode,factor,nprint,info,nfev,njev,ipvt,qtf,&
            wa1,wa2,wa3,wa4)
        if (info == 8) then
            info = 4
        end if

    end if

    end subroutine lmder1

    !
    ! Second easy to use version, but with more options
    !
    subroutine lmder2(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol,maxfev,factor,nprint,info,nfev,njev)
    integer, intent(in) :: m,n,maxfev,nprint
    integer, intent(out) :: info,nfev,njev
    real(dp), intent(in) :: ftol,gtol,xtol,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(m), intent(out) :: fvec
    real(dp), dimension(m,n), intent(out) :: fjac
    !external fcn
    class(multi_vfunctor_fdf), intent(in) :: fcn

    ! local variables
    integer :: mode
    !integer :: lwa
    real(dp) :: zero
    !real(dp), allocatable, dimension(:) :: wa
    !integer, allocatable, dimension(:) :: ipvt
    !real(dp), dimension(5*n+m) :: wa
    real(dp), dimension(n) :: diag, qtf, wa1, wa2, wa3
    real(dp), dimension(m) :: wa4
    integer, dimension(n) :: ipvt
    data zero /0.0d0/

    info = 0

    ! check the input parameters for errors.
    if (n > 0 .and. m >= n .and. ftol >= zero .and. xtol >= zero .and. gtol >= zero) then

        ! allocate needed arrays
        !lwa = 5*n + m
        !allocate( ipvt(n), wa(lwa) )

        ! set parameters
        mode = 1

        ! call lmder
        ! use wa to construct required arrays
        !call lmder(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol,maxfev, &
        !    wa(1),mode,factor,nprint,info,nfev,njev,ipvt,wa(n+1),&
        !    wa(2*n+1),wa(3*n+1),wa(4*n+1),wa(5*n+1))
        call lmder(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol,maxfev, &
            diag,mode,factor,nprint,info,nfev,njev,ipvt,qtf,&
            wa1,wa2,wa3,wa4)
        if (info == 8) then
            info = 4
        end if

    end if

    end subroutine lmder2

    !     **********
    !
    !     subroutine lmder
    !
    !     The purpose of lmder is to minimize the sum of the squares of
    !     m nonlinear functions in n variables by a modification of
    !     the levenberg-marquardt algorithm. The user must provide a
    !     subroutine which calculates the functions and the jacobian.
    !
    !     The subroutine statement is
    !
    !       subroutine lmder(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol,
    !                        maxfev,diag,mode,factor,nprint,info,nfev,
    !                        njev,ipvt,qtf,wa1,wa2,wa3,wa4)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the functions and the
    !         jacobian.  This functor object should be an extension of
    !         the abstract type multi_vfunctor_fdf (see function_types.f90)
    !         and contain the definitions for the evaluate and
    !         evaluate_jacobian subroutines.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !
    !         subroutine evaluate_jacobian(fcn,x,fjac)
    !         class(multi_vfunctor_fdf), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:,:), intent(out) :: fjac
    !         end subroutine evaluate_jacobian
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         evaluate_jacobian calculates the jacobian at x and
    !         return this matrix in fjac.
    !         ---------
    !
    !       m is a positive integer input variable set to the number
    !         of functions.
    !
    !       n is a positive integer input variable set to the number
    !         of variables. n must not exceed m.
    !
    !       x is an array of length n. on input x must contain
    !         an initial estimate of the solution vector. on output x
    !         contains the final estimate of the solution vector.
    !
    !       fvec is an output array of length m which contains
    !         the functions evaluated at the output x.
    !
    !       fjac is an output m by n array. the upper n by n submatrix
    !         of fjac contains an upper triangular matrix r with
    !         diagonal elements of nonincreasing magnitude such that
    !
    !                t     t           t
    !               p *(jac *jac)*p = r *r,
    !
    !         where p is a permutation matrix and jac is the final
    !         calculated jacobian. column j of p is column ipvt(j)
    !         (see below) of the identity matrix. the lower trapezoidal
    !         part of fjac contains information generated during
    !         the computation of r.
    !
    !       ftol is a nonnegative input variable. termination
    !         occurs when both the actual and predicted relative
    !         reductions in the sum of squares are at most ftol.
    !         therefore, ftol measures the relative error desired
    !         in the sum of squares.
    !
    !       xtol is a nonnegative input variable. termination
    !         occurs when the relative error between two consecutive
    !         iterates is at most xtol. therefore, xtol measures the
    !         relative error desired in the approximate solution.
    !
    !       gtol is a nonnegative input variable. termination
    !         occurs when the cosine of the angle between fvec and
    !         any column of the jacobian is at most gtol in absolute
    !         value. therefore, gtol measures the orthogonality
    !         desired between the function vector and the columns
    !         of the jacobian.
    !
    !       maxfev is a positive integer input variable. termination
    !         occurs when the number of calls to fcn with iflag = 1
    !         has reached maxfev.
    !
    !       diag is an array of length n. if mode = 1 (see
    !         below), diag is internally set. if mode = 2, diag
    !         must contain positive entries that serve as
    !         multiplicative scale factors for the variables.
    !
    !       mode is an integer input variable. if mode = 1, the
    !         variables will be scaled internally. if mode = 2,
    !         the scaling is specified by the input diag. other
    !         values of mode are equivalent to mode = 1.
    !
    !       factor is a positive input variable used in determining the
    !         initial step bound. this bound is set to the product of
    !         factor and the euclidean norm of diag*x if nonzero, or else
    !         to factor itself. in most cases factor should lie in the
    !         interval (.1,100.).100. is a generally recommended value.
    !
    !       nprint is an integer input variable that enables controlled
    !         printing of iterates if it is positive. in this case,
    !         fcn is called with iflag = 0 at the beginning of the first
    !         iteration and every nprint iterations thereafter and
    !         immediately prior to return, with x, fvec, and fjac
    !         available for printing. fvec and fjac should not be
    !         altered. if nprint is not positive, no special calls
    !         of fcn with iflag = 0 are made.
    !
    !       info is an integer output variable. if the user has
    !         terminated execution, info is set to the (negative)
    !         value of iflag. see description of fcn. otherwise,
    !         info is set as follows.
    !
    !         info = 0  improper input parameters.
    !
    !         info = 1  both actual and predicted relative reductions
    !                   in the sum of squares are at most ftol.
    !
    !         info = 2  relative error between two consecutive iterates
    !                   is at most xtol.
    !
    !         info = 3  conditions for info = 1 and info = 2 both hold.
    !
    !         info = 4  the cosine of the angle between fvec and any
    !                   column of the jacobian is at most gtol in
    !                   absolute value.
    !
    !         info = 5  number of calls to fcn with iflag = 1 has
    !                   reached maxfev.
    !
    !         info = 6  ftol is too small. no further reduction in
    !                   the sum of squares is possible.
    !
    !         info = 7  xtol is too small. no further improvement in
    !                   the approximate solution x is possible.
    !
    !         info = 8  gtol is too small. fvec is orthogonal to the
    !                   columns of the jacobian to machine precision.
    !
    !       nfev is an integer output variable set to the number of
    !         calls to fcn%evaluate.
    !
    !       njev is an integer output variable set to the number of
    !         calls to fcn%evaluate_jacobian.
    !
    !       ipvt is an integer output array of length n. ipvt
    !         defines a permutation matrix p such that jac*p = q*r,
    !         where jac is the final calculated jacobian, q is
    !         orthogonal (not stored), and r is upper triangular
    !         with diagonal elements of nonincreasing magnitude.
    !         column j of p is column ipvt(j) of the identity matrix.
    !
    !       qtf is an output array of length n which contains
    !         the first n elements of the vector (q transpose)*fvec.
    !
    !       wa1, wa2, and wa3 are work arrays of length n.
    !
    !       wa4 is a work array of length m.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... dpmpar,enorm,lmpar,qrfac
    !
    !       fortran-supplied ... dabs,dmax1,dmin1,dsqrt,mod
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine lmder(fcn,m,n,x,fvec,fjac,ftol,xtol,gtol, &
        maxfev,diag,mode,factor,nprint,info,nfev,njev, &
        ipvt,qtf,wa1,wa2,wa3,wa4)
    integer, intent(in) :: m,n,maxfev,mode,nprint
    integer, intent(out) :: info,nfev,njev
    integer, dimension(n), intent(out) :: ipvt
    real(dp), intent(in) :: ftol,xtol,gtol,factor
    real(dp), dimension(n), intent(inout) :: x
    real(dp), dimension(m), intent(out) :: fvec
    real(dp), dimension(m,n), intent(out) :: fjac
    real(dp), dimension(n), intent(inout) :: diag
    real(dp), dimension(n), intent(out) :: qtf
    real(dp), dimension(n), intent(inout) :: wa1, wa2, wa3
    real(dp), dimension(m), intent(inout) :: wa4
    !external fcn
    class(multi_vfunctor_fdf), intent(in) :: fcn

    ! local variables
    integer :: i,iter,j,l
    real(dp) :: actred,delta,dirder,epsmch,fnorm,fnorm1,gnorm
    real(dp) :: one,par,pnorm,prered,p1,p5,p25,p75,p0001,ratio
    real(dp) :: sum_val,temp,temp1,temp2,xnorm,zero
    logical :: bad_inputs
    logical :: continue_outer, continue_inner

    data one,p1,p5,p25,p75,p0001,zero /1.0d0,1.0d-1,5.0d-1,2.5d-1,7.5d-1,1.0d-4,0.0d0/

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    info = 0
    nfev = 0
    njev = 0

    bad_inputs = n <= 0 .or. m < n &
        .or. ftol < zero .or. xtol < zero .or. gtol < zero &
        .or. maxfev <= 0 .or. factor <= zero

    if (.not. bad_inputs) then
        if (mode == 2) then
            bad_inputs = any(diag <= zero)
        end if
    end if

    if (.not. bad_inputs) then

        !  evaluate the function at the starting point
        ! and calculate its norm.
        !iflag = 1
        !call fcn(m,n,x,fvec,fjac,ldfjac,iflag)
        call fcn%evaluate(x,fvec)
        nfev = 1
        fnorm = enorm(m,fvec)

        ! initialize levenberg-marquardt parameter and iteration counter.
        par = zero
        iter = 1

        ! beginning of the outer loop.
        !30      continue
        continue_outer = .true.
        do while (continue_outer)

            ! calculate the jacobian matrix.
            !iflag = 2
            !call fcn(m,n,x,fvec,fjac,ldfjac,iflag)
            call fcn%evaluate_jacobian(x,fjac)
            njev = njev + 1

            ! if requested, call fcn to enable printing of iterates.
            if (nprint > 0) then
                if (mod(iter-1,nprint) == 0) then
                    call print_iterates(x,fvec,iter,nfev)
                end if
            end if

            ! compute the qr factorization of the jacobian.
            call qrfac(m,n,fjac,m,.true.,ipvt,n,wa1,wa2,wa3)

            ! on the first iteration and if mode is 1, scale according
            ! to the norms of the columns of the initial jacobian.
            if (iter == 1) then

                if (mode /= 2) then
                    do j = 1,n
                        diag(j) = wa2(j)
                        if (wa2(j) == zero) then
                            diag(j) = one
                        end if
                    end do
                end if

                ! on the first iteration, calculate the norm of the scaled x
                ! and initialize the step bound delta.
                do j = 1,n
                    wa3(j) = diag(j)*x(j)
                end do
                xnorm = enorm(n,wa3)
                delta = factor*xnorm
                if (delta == zero) then
                    delta = factor
                end if
            end if

            ! form (q transpose)*fvec and store the first n components in qtf.
            do i = 1,m
                wa4(i) = fvec(i)
            end do
            do j = 1,n
                if (fjac(j,j) /= zero) then
                    sum_val = zero
                    do i = j,m
                        sum_val = sum_val + fjac(i,j)*wa4(i)
                    end do
                    temp = -sum_val/fjac(j,j)
                    do i = j,m
                        wa4(i) = wa4(i) + fjac(i,j)*temp
                    end do
                end if
                fjac(j,j) = wa1(j)
                qtf(j) = wa4(j)
            end do

            ! compute the norm of the scaled gradient.
            gnorm = zero
            if (fnorm /= zero) then
                do j = 1,n
                    l = ipvt(j)
                    if (wa2(l) /= zero) then
                        sum_val = zero
                        do i = 1,j
                            sum_val = sum_val + fjac(i,j)*(qtf(i)/fnorm)
                        end do
                        gnorm = dmax1(gnorm,dabs(sum_val/wa2(l)))
                    end if
                end do
            end if

            ! test for convergence of the gradient norm.
            if (gnorm <= gtol) then
                info = 4
            end if
            if (info /= 0) then
                !go to 300
                continue_outer = .false.
                continue_inner = .false.
                cycle
            end if
            ! rescale if necessary.
            if (mode /= 2) then
                do j = 1,n
                    diag(j) = dmax1(diag(j),wa2(j))
                end do
            end if

            ! beginning of the inner loop.
            !200     continue
            continue_inner = .true.
            do while (continue_inner)

                ! determine the levenberg-marquardt parameter.
                call lmpar(n,fjac,m,ipvt,diag,qtf,delta,par,wa1,wa2,wa3,wa4)

                ! store the direction p and x + p. calculate the norm of p.
                do j = 1,n
                    wa1(j) = -wa1(j)
                    wa2(j) = x(j) + wa1(j)
                    wa3(j) = diag(j)*wa1(j)
                end do
                pnorm = enorm(n,wa3)

                ! on the first iteration, adjust the initial step bound.
                if (iter == 1) then
                    delta = dmin1(delta,pnorm)
                end if

                ! evaluate the function at x + p and calculate its norm.
                !iflag = 1
                !call fcn(m,n,wa2,wa4,fjac,ldfjac,iflag)
                call fcn%evaluate(wa2,wa4)
                nfev = nfev + 1
                fnorm1 = enorm(m,wa4)

                ! compute the scaled actual reduction.
                actred = -one
                if (p1*fnorm1 < fnorm) then
                    actred = one - (fnorm1/fnorm)**2
                end if

                ! compute the scaled predicted reduction and
                ! the scaled directional derivative.
                do j = 1,n
                    wa3(j) = zero
                    l = ipvt(j)
                    temp = wa1(l)
                    do i = 1,j
                        wa3(i) = wa3(i) + fjac(i,j)*temp
                    end do
                end do
                temp1 = enorm(n,wa3)/fnorm
                temp2 = (dsqrt(par)*pnorm)/fnorm
                prered = temp1**2 + temp2**2/p5
                dirder = -(temp1**2 + temp2**2)

                ! compute the ratio of the actual to the predicted
                ! reduction.
                ratio = zero
                if (prered /= zero) then
                    ratio = actred/prered
                end if

                ! update the step bound.
                if (ratio <= p25) then
                    if (actred >= zero) then
                        temp = p5
                    else
                        temp = p5*dirder/(dirder + p5*actred)
                    end if
                    if (p1*fnorm1 >= fnorm .or. temp < p1) then
                        temp = p1
                    end if
                    delta = temp*dmin1(delta,pnorm/p1)
                    par = par/temp
                else if (par == zero .or. ratio >= p75) then
                    delta = pnorm/p5
                    par = p5*par
                end if

                ! test for successful iteration.
                if (ratio >= p0001) then
                    ! successful iteration. update x, fvec, and their norms.
                    do j = 1,n
                        x(j) = wa2(j)
                        wa2(j) = diag(j)*x(j)
                    end do
                    do i = 1,m
                        fvec(i) = wa4(i)
                    end do
                    xnorm = enorm(n,wa2)
                    fnorm = fnorm1
                    iter = iter + 1
                end if

                ! tests for convergence.
                if (dabs(actred) <= ftol .and. prered <= ftol .and. p5*ratio <= one) then
                    info = 1
                end if
                if (delta <= xtol*xnorm) then
                    info = 2
                end if
                if (dabs(actred) <= ftol .and. prered <= ftol .and. p5*ratio <= one .and. info == 2) then
                    info = 3
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! tests for termination and stringent tolerances.
                if (nfev >= maxfev) then
                    info = 5
                end if
                if (dabs(actred) <= epsmch .and. prered <= epsmch .and. p5*ratio <= one) then
                    info = 6
                end if
                if (delta <= epsmch*xnorm) then
                    info = 7
                end if
                if (gnorm <= epsmch) then
                    info = 8
                end if
                if (info /= 0) then
                    !go to 300
                    continue_outer = .false.
                    continue_inner = .false.
                    cycle
                end if

                ! end of the inner loop. repeat if iteration unsuccessful.
                !if (ratio < p0001) go to 200
                continue_inner = (ratio < p0001)
            end do

            ! end of the outer loop.
            !go to 30
        end do

    end if

    !300 continue

    ! print iterates if requested
    if (nprint > 0) then
        call print_completion("LMDER", x, fvec, iter, nfev, info)
    end if

    end subroutine lmder

    ! *********************************************
    ! subroutine print_iterates
    ! *********************************************
    ! prints x and fvec to screen
    subroutine print_iterates(x,fvec,iter,nfev)
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(in) :: fvec
    integer, intent(in) :: iter, nfev

    print *, " "
    print '(" Iteration: ", I0, ", Function Evaluations: ", I0)', iter, nfev
    print '(" The corresponding x is:"/(2E25.16E3))', x
    print '(" The corresponding fvec is:"/(2E25.16E3))', fvec

    end subroutine print_iterates

    ! *********************************************
    ! subroutine print_completion
    ! *********************************************
    ! prints final message to screen with resulting solution
    subroutine print_completion(name, x, fvec, iter, nfev, info)
    character(len=*), intent(in) :: name
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(in) :: fvec
    integer, intent(in) :: iter, nfev, info

    print *, "-------------------------------------------------"
    print '(1X, A5, " completed with info = ", I0)', name, info
    print '(" Iterations: ", I0)', iter
    print '(" Function Evaluations: ", I0)', nfev
    print '(" The final x is:"/(2E25.16E3))', x
    print '(" The corresponding fvec is:"/(2E25.16E3))', fvec
    print *, "-------------------------------------------------"

    end subroutine print_completion

    !     **********
    !
    !     subroutine dogleg
    !
    !     Given an m by n matrix a, an n by n nonsingular diagonal
    !     matrix d, an m-vector b, and a positive number delta, the
    !     problem is to determine the convex combination x of the
    !     gauss-newton and scaled gradient directions that minimizes
    !     (a*x - b) in the least squares sense, subject to the
    !     restriction that the euclidean norm of d*x be at most delta.
    !
    !     This subroutine completes the solution of the problem
    !     if it is provided with the necessary information from the
    !     qr factorization of a. That is, if a = q*r, where q has
    !     orthogonal columns and r is an upper triangular matrix,
    !     then dogleg expects the full upper triangle of r and
    !     the first n components of (q transpose)*b.
    !
    !     The subroutine statement is
    !
    !       subroutine dogleg(n,r,lr,diag,qtb,delta,x,wa1,wa2)
    !
    !     where
    !
    !       n is a positive integer input variable set to the order of r.
    !
    !       r is an input array of length lr which must contain the upper
    !         triangular matrix r stored by rows.
    !
    !       lr is a positive integer input variable not less than
    !         (n*(n+1))/2.
    !
    !       diag is an input array of length n which must contain the
    !         diagonal elements of the matrix d.
    !
    !       qtb is an input array of length n which must contain the first
    !         n elements of the vector (q transpose)*b.
    !
    !       delta is a positive input variable which specifies an upper
    !         bound on the euclidean norm of d*x.
    !
    !       x is an output array of length n which contains the desired
    !         convex combination of the gauss-newton direction and the
    !         scaled gradient direction.
    !
    !       wa1 and wa2 are work arrays of length n.
    !
    !     subprograms called
    !
    !       minpack-supplied ... dpmpar,enorm
    !
    !       fortran-supplied ... dabs,dmax1,dmin1,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine dogleg(n,r,lr,diag,qtb,delta,x,wa1,wa2)
    integer, intent(in) :: n,lr
    real(dp), intent(in) :: delta
    real(dp), dimension(lr), intent(in) :: r
    real(dp), dimension(n), intent(in) :: diag, qtb
    real(dp), dimension(n), intent(out) :: x
    real(dp), dimension(n), intent(inout) :: wa1, wa2

    ! local variables
    integer :: i,j,jj,jp1,k,l
    real(dp) :: alpha,bnorm,epsmch,gnorm,one,qnorm,sgnorm,sum_val
    real(dp) :: temp,zero
    data one,zero /1.0d0,0.0d0/

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    ! first, calculate the gauss-newton direction.
    jj = (n*(n + 1))/2 + 1
    do k = 1,n
        j = n - k + 1
        jp1 = j + 1
        jj = jj - k
        l = jj + 1
        sum_val = zero
        if (n >= jp1) then
            do i = jp1, n
                sum_val = sum_val + r(l)*x(i)
                l = l + 1
            end do
        end if
        temp = r(jj)

        if (temp == zero) then
            l = j
            do i = 1,j
                temp = dmax1(temp,dabs(r(l)))
                l = l + n - i
            end do
            temp = epsmch*temp
            if (temp == zero) then
                temp = epsmch
            end if
        end if
        x(j) = (qtb(j) - sum_val)/temp
    end do

    ! test whether the gauss-newton direction is acceptable.
    do j = 1,n
        wa1(j) = zero
        wa2(j) = diag(j)*x(j)
    end do
    qnorm = enorm(n,wa2)

    if (qnorm > delta) then

        ! the gauss-newton direction is not acceptable.
        ! next, calculate the scaled gradient direction.
        l = 1
        do j = 1, n
            temp = qtb(j)
            do i = j,n
                wa1(i) = wa1(i) + r(l)*temp
                l = l + 1
            end do
            wa1(j) = wa1(j)/diag(j)
        end do

        ! calculate the norm of the scaled gradient and test for
        ! the special case in which the scaled gradient is zero.
        gnorm = enorm(n,wa1)
        sgnorm = zero
        alpha = delta/qnorm

        if (gnorm /= zero) then

            ! calculate the point along the scaled gradient
            ! at which the quadratic is minimized.
            do j = 1,n
                wa1(j) = (wa1(j)/gnorm)/diag(j)
            end do
            l = 1
            do j = 1,n
                sum_val = zero
                do i = j,n
                    sum_val = sum_val + r(l)*wa1(i)
                    l = l + 1
                end do
                wa2(j) = sum_val
            end do
            temp = enorm(n,wa2)
            sgnorm = (gnorm/temp)/temp

            ! test whether the scaled gradient direction is acceptable.
            alpha = zero
            if (sgnorm < delta) then
                ! the scaled gradient direction is not acceptable.
                ! finally, calculate the point along the dogleg
                ! at which the quadratic is minimized.
                bnorm = enorm(n,qtb)
                temp = (bnorm/gnorm)*(bnorm/qnorm)*(sgnorm/delta)
                temp = temp - (delta/qnorm)*(sgnorm/delta)**2
                temp = temp + dsqrt((temp-(delta/qnorm))**2 +(one-(delta/qnorm)**2)*(one-(sgnorm/delta)**2))
                alpha = ((delta/qnorm)*(one - (sgnorm/delta)**2))/temp
            end if

        end if

        ! form appropriate convex combination of the gauss-newton
        ! direction and the scaled gradient direction.
        temp = (one - alpha)*dmin1(sgnorm,delta)
        do j = 1,n
            x(j) = temp*wa1(j) + alpha*x(j)
        end do

    end if

    end subroutine dogleg


    !     **********
    !
    !     Function dpmpar
    !
    !     This function provides double precision machine parameters
    !     when the appropriate set of data statements is activated (by
    !     removing the ! from column 1) and all other data statements are
    !     rendered inactive. Most of the parameter values were obtained
    !     from the corresponding Bell Laboratories Port Library function.
    !
    !     The function statement is
    !
    !       real(dp) function dpmpar(i)
    !
    !     where
    !
    !       i is an integer input variable set to 1, 2, or 3 which
    !         selects the desired machine parameter. If the machine has
    !         t base b digits and its smallest and largest exponents are
    !         emin and emax, respectively, then these parameters are
    !
    !         dpmpar(1) = b**(1 - t), the machine precision,
    !
    !         dpmpar(2) = b**(emin - 1), the smallest magnitude,
    !
    !         dpmpar(3) = b**emax*(1 - b**(-t)), the largest magnitude.
    !
    !     Argonne National Laboratory. MINPACK Project. November 1996.
    !     Burton S. Garbow, Kenneth E. Hillstrom, Jorge J. More'
    !
    !     **********

    real(dp) function dpmpar(i)
    integer, intent(in) :: i

    ! local variables
    !integer mcheps(4)
    !integer minmag(4)
    !integer maxmag(4)
    real(dp), dimension(3) :: dmach
    !equivalence (dmach(1),mcheps(1))
    !equivalence (dmach(2),minmag(1))
    !equivalence (dmach(3),maxmag(1))
    !
    !     Machine constants for the IBM 360/370 series,
    !     the Amdahl 470/V6, the ICL 2900, the Itel AS/6,
    !     the Xerox Sigma 5/7/9 and the Sel systems 85/86.
    !
    !     data mcheps(1),mcheps(2) / z34100000, z00000000 /
    !     data minmag(1),minmag(2) / z00100000, z00000000 /
    !     data maxmag(1),maxmag(2) / z7fffffff, zffffffff /
    !
    !     Machine constants for the Honeywell 600/6000 series.
    !
    !     data mcheps(1),mcheps(2) / o606400000000, o000000000000 /
    !     data minmag(1),minmag(2) / o402400000000, o000000000000 /
    !     data maxmag(1),maxmag(2) / o376777777777, o777777777777 /
    !
    !     Machine constants for the CDC 6000/7000 series.
    !
    !     data mcheps(1) / 15614000000000000000b /
    !     data mcheps(2) / 15010000000000000000b /
    !
    !     data minmag(1) / 00604000000000000000b /
    !     data minmag(2) / 00000000000000000000b /
    !
    !     data maxmag(1) / 37767777777777777777b /
    !     data maxmag(2) / 37167777777777777777b /
    !
    !     Machine constants for the PDP-10 (KA processor).
    !
    !     data mcheps(1),mcheps(2) / "114400000000, "000000000000 /
    !     data minmag(1),minmag(2) / "033400000000, "000000000000 /
    !     data maxmag(1),maxmag(2) / "377777777777, "344777777777 /
    !
    !     Machine constants for the PDP-10 (KI processor).
    !
    !     data mcheps(1),mcheps(2) / "104400000000, "000000000000 /
    !     data minmag(1),minmag(2) / "000400000000, "000000000000 /
    !     data maxmag(1),maxmag(2) / "377777777777, "377777777777 /
    !
    !     Machine constants for the PDP-11.
    !
    !     data mcheps(1),mcheps(2) /   9472,      0 /
    !     data mcheps(3),mcheps(4) /      0,      0 /
    !
    !     data minmag(1),minmag(2) /    128,      0 /
    !     data minmag(3),minmag(4) /      0,      0 /
    !
    !     data maxmag(1),maxmag(2) /  32767,     -1 /
    !     data maxmag(3),maxmag(4) /     -1,     -1 /
    !
    !     Machine constants for the Burroughs 6700/7700 systems.
    !
    !     data mcheps(1) / o1451000000000000 /
    !     data mcheps(2) / o0000000000000000 /
    !
    !     data minmag(1) / o1771000000000000 /
    !     data minmag(2) / o7770000000000000 /
    !
    !     data maxmag(1) / o0777777777777777 /
    !     data maxmag(2) / o7777777777777777 /
    !
    !     Machine constants for the Burroughs 5700 system.
    !
    !     data mcheps(1) / o1451000000000000 /
    !     data mcheps(2) / o0000000000000000 /
    !
    !     data minmag(1) / o1771000000000000 /
    !     data minmag(2) / o0000000000000000 /
    !
    !     data maxmag(1) / o0777777777777777 /
    !     data maxmag(2) / o0007777777777777 /
    !
    !     Machine constants for the Burroughs 1700 system.
    !
    !     data mcheps(1) / zcc6800000 /
    !     data mcheps(2) / z000000000 /
    !
    !     data minmag(1) / zc00800000 /
    !     data minmag(2) / z000000000 /
    !
    !     data maxmag(1) / zdffffffff /
    !     data maxmag(2) / zfffffffff /
    !
    !     Machine constants for the Univac 1100 series.
    !
    !     data mcheps(1),mcheps(2) / o170640000000, o000000000000 /
    !     data minmag(1),minmag(2) / o000040000000, o000000000000 /
    !     data maxmag(1),maxmag(2) / o377777777777, o777777777777 /
    !
    !     Machine constants for the Data General Eclipse S/200.
    !
    !     Note - it may be appropriate to include the following card -
    !     static dmach(3)
    !
    !     data minmag/20k,3*0/,maxmag/77777k,3*177777k/
    !     data mcheps/32020k,3*0/
    !
    !     Machine constants for the Harris 220.
    !
    !     data mcheps(1),mcheps(2) / '20000000, '00000334 /
    !     data minmag(1),minmag(2) / '20000000, '00000201 /
    !     data maxmag(1),maxmag(2) / '37777777, '37777577 /
    !
    !     Machine constants for the Cray-1.
    !
    !     data mcheps(1) / 0376424000000000000000b /
    !     data mcheps(2) / 0000000000000000000000b /
    !
    !     data minmag(1) / 0200034000000000000000b /
    !     data minmag(2) / 0000000000000000000000b /
    !
    !     data maxmag(1) / 0577777777777777777777b /
    !     data maxmag(2) / 0000007777777777777776b /
    !
    !     Machine constants for the Prime 400.
    !
    !     data mcheps(1),mcheps(2) / :10000000000, :00000000123 /
    !     data minmag(1),minmag(2) / :10000000000, :00000100000 /
    !     data maxmag(1),maxmag(2) / :17777777777, :37777677776 /
    !
    !     Machine constants for the VAX-11.
    !
    !     data mcheps(1),mcheps(2) /   9472,  0 /
    !     data minmag(1),minmag(2) /    128,  0 /
    !     data maxmag(1),maxmag(2) / -32769, -1 /
    !
    !     Machine constants for IEEE machines.
    !
    !
    !data dmach(1) /2.22044604926d-16/
    !data dmach(2) /2.22507385852d-308/
    !data dmach(3) /1.79769313485d+308/

    ! updated by Patrick Macnamara
    ! using Fortran 95 standard intrinsics
    dmach(1) = epsilon(dpmpar)
    dmach(2) = tiny(dpmpar)
    dmach(3) = huge(dpmpar)

    ! select requested machine parameter
    dpmpar = dmach(i)

    end function dpmpar

    !     **********
    !
    !     function enorm
    !
    !     Given an n-vector x, this function calculates the
    !     Euclidean norm of x.
    !
    !     The euclidean norm is computed by accumulating the sum of
    !     squares in three different sums. The sums of squares for the
    !     small and large components are scaled so that no overflows
    !     occur. Non-destructive underflows are permitted. Underflows
    !     and overflows do not occur in the computation of the unscaled
    !     sum of squares for the intermediate components.
    !     The definitions of small, intermediate and large components
    !     depend on two constants, rdwarf and rgiant. The main
    !     restrictions on these constants are that rdwarf**2 not
    !     underflow and rgiant**2 not overflow. The constants
    !     given here are suitable for every known computer.
    !
    !     The function statement is
    !
    !       real(dp) function enorm(n,x)
    !
    !     where
    !
    !       n is a positive integer input variable.
    !
    !       x is an input array of length n.
    !
    !     subprograms called
    !
    !       fortran-supplied ... dabs,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    real(dp) function enorm(n,x)
    integer, intent(in) :: n
    real(dp), dimension(n), intent(in) :: x

    ! local variables
    integer :: i
    real(dp) :: agiant,floatn,one,rdwarf,rgiant,s1,s2,s3,xabs
    real(dp) :: x1max,x3max,zero
    data one,zero,rdwarf,rgiant /1.0d0,0.0d0,3.834d-20,1.304d19/

    s1 = zero
    s2 = zero
    s3 = zero
    x1max = zero
    x3max = zero
    floatn = n
    agiant = rgiant/floatn

    do i = 1,n

        xabs = dabs(x(i))
        if (xabs > rdwarf .and. xabs < agiant) then
            ! sum for intermediate components.
            s2 = s2 + xabs**2
        else if( xabs <= rdwarf ) then
            ! sum for small components.
            if (xabs <= x3max) then
                if (xabs /= zero) then
                    s3 = s3 + (xabs/x3max)**2
                end if
            else
                s3 = one + s3*(x3max/xabs)**2
                x3max = xabs
            end if
        else
            ! sum for large components.
            if (xabs <= x1max)  then
                s1 = s1 + (xabs/x1max)**2
            else
                s1 = one + s1*(x1max/xabs)**2
                x1max = xabs
            end if
        end if

    end do

    ! calculation of norm
    if (s1 == zero) then
        if (s2 == zero) then
            enorm = x3max*dsqrt(s3)
        else
            if (s2 >= x3max) then
                enorm = dsqrt(s2*(one+(x3max/s2)*(x3max*s3)))
            else
                enorm = dsqrt(x3max*((s2/x3max)+(x3max*s3)))
            end if
        end if
    else
        enorm = x1max*dsqrt(s1+(s2/x1max)/x1max)
    end if

    end function enorm

    !     **********
    !
    !     subroutine fdjac1
    !
    !     This subroutine computes a forward-difference approximation
    !     to the n by n jacobian matrix associated with a specified
    !     problem of n functions in n variables. If the jacobian has
    !     a banded form, then function evaluations are saved by only
    !     approximating the nonzero terms.
    !
    !     The subroutine statement is
    !
    !       subroutine fdjac1(fcn,n,x,fvec,fjac,ml,mu,epsfcn,wa1,wa2)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the function.
    !         This functor object should be an extension of
    !         the abstract type multi_vfunctor (see function_types.f90)
    !         and contain the definition for the evaluate
    !         subroutine.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         ---------
    !
    !       n is a positive integer input variable set to the number
    !         of functions and variables.
    !
    !       x is an input array of length n.
    !
    !       fvec is an input array of length n which must contain the
    !         functions evaluated at x.
    !
    !       fjac is an output n by n array which contains the
    !         approximation to the jacobian matrix evaluated at x.
    !
    !       ml is a nonnegative integer input variable which specifies
    !         the number of subdiagonals within the band of the
    !         jacobian matrix. if the jacobian is not banded, set
    !         ml to at least n - 1.
    !
    !       mu is a nonnegative integer input variable which specifies
    !         the number of superdiagonals within the band of the
    !         jacobian matrix. If the jacobian is not banded, set
    !         mu to at least n - 1.
    !
    !       epsfcn is an input variable used in determining a suitable
    !         step length for the forward-difference approximation. This
    !         approximation assumes that the relative errors in the
    !         functions are of the order of epsfcn. If epsfcn is less
    !         than the machine precision, it is assumed that the relative
    !         errors in the functions are of the order of the machine
    !         precision.
    !
    !       wa1 and wa2 are work arrays of length n. if ml + mu + 1 is at
    !         least n, then the jacobian is considered dense, and wa2 is
    !         not referenced.
    !
    !     subprograms called
    !
    !       minpack-supplied ... dpmpar
    !
    !       fortran-supplied ... dabs,dmax1,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine fdjac1(fcn,n,x,fvec,fjac,ml,mu,epsfcn,wa1,wa2)
    integer, intent(in) :: n,ml,mu
    real(dp), intent(in) :: epsfcn
    real(dp), dimension(n), intent(in) :: x, fvec
    real(dp), dimension(n,n), intent(out) :: fjac
    real(dp), dimension(n), intent(inout) :: wa1, wa2
    !external fcn
    !interface
    !    subroutine fcn(x, fvec)
    !        import :: dp
    !        implicit none
    !        real(dp), dimension(:), intent(in) :: x
    !        real(dp), dimension(:), intent(out) :: fvec
    !    end subroutine fcn
    !end interface
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: i,j,k,msum
    real(dp) :: eps,epsmch,h,temp,zero
    !real(dp), allocatable, dimension(:) :: xcopy
    real(dp), dimension(n) :: xcopy
    data zero /0.0d0/

    ! create a copy of x
    !allocate (xcopy(n))
    xcopy = x

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    eps = dsqrt(dmax1(epsfcn,epsmch))
    msum = ml + mu + 1

    if (msum >= n) then
        ! computation of dense approximate jacobian.
        do j = 1,n
            temp = xcopy(j)
            !h = eps*dabs(temp)
            !if (h == zero) then
            !    h = eps
            !end if
            h = eps
            xcopy(j) = temp + h
            !call fcn(n,xcopy,wa1)
            call fcn%evaluate(xcopy,wa1)
            xcopy(j) = temp
            do i = 1,n
                fjac(i,j) = (wa1(i) - fvec(i))/h
            end do
        end do

    else
        ! computation of banded approximate jacobian.
        do k = 1,msum
            do j = k,n,msum
                wa2(j) = xcopy(j)
                !h = eps*dabs(wa2(j))
                !if (h == zero) then
                !    h = eps
                !end if
                h = eps
                xcopy(j) = wa2(j) + h
            end do
            !call fcn(n,xcopy,wa1)
            call fcn%evaluate(xcopy,wa1)
            do j = k,n,msum
                xcopy(j) = wa2(j)
                !h = eps*dabs(wa2(j))
                !if (h == zero) then
                !    h = eps
                !end if
                h = eps
                do i = 1,n
                    fjac(i,j) = zero
                    if (i >= j - mu .and. i <= j + ml) then
                        fjac(i,j) = (wa1(i) - fvec(i))/h
                    end if
                end do
            end do
        end do
    end if


    end subroutine fdjac1

    !     **********
    !
    !     subroutine fdjac2
    !
    !     This subroutine computes a forward-difference approximation
    !     to the m by n jacobian matrix associated with a specified
    !     problem of m functions in n variables.
    !
    !     The subroutine statement is
    !
    !       subroutine fdjac2(fcn,m,n,x,fvec,fjac,ldfjac,epsfcn,wa)
    !
    !     where
    !
    !       fcn is the name of the user-supplied functor object
    !         which can be used to calculate the function.
    !         This functor object should be an extension of
    !         the abstract type multi_vfunctor (see function_types.f90)
    !         and contain the definition for the evaluate
    !         subroutine.
    !
    !         subroutine evaluate(fcn,x,fvec)
    !         class(multi_vfunctor), intent(in) :: fcn
    !         real(dp), dimension(:), intent(in) :: x
    !         real(dp), dimension(:), intent(out) :: fvec
    !         end subroutine evaluate
    !         ----------
    !         evaluate calculates the functions at x and
    !         return this vector in fvec.
    !         ---------
    !
    !       m is a positive integer input variable set to the number
    !         of functions.
    !
    !       n is a positive integer input variable set to the number
    !         of variables. n must not exceed m.
    !
    !       x is an input array of length n.
    !
    !       fvec is an input array of length m which must contain the
    !         functions evaluated at x.
    !
    !       fjac is an output m by n array which contains the
    !         approximation to the jacobian matrix evaluated at x.
    !
    !       ldfjac is a positive integer input variable not less than m
    !         which specifies the leading dimension of the array fjac.
    !
    !       epsfcn is an input variable used in determining a suitable
    !         step length for the forward-difference approximation. This
    !         approximation assumes that the relative errors in the
    !         functions are of the order of epsfcn. If epsfcn is less
    !         than the machine precision, it is assumed that the relative
    !         errors in the functions are of the order of the machine
    !         precision.
    !
    !       wa is a work array of length m.
    !
    !     subprograms called
    !
    !       user-supplied ...... fcn
    !
    !       minpack-supplied ... dpmpar
    !
    !       fortran-supplied ... dabs,dmax1,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine fdjac2(fcn,m,n,x,fvec,fjac,ldfjac,epsfcn,wa)
    integer, intent(in) :: m,n,ldfjac
    real(dp), intent(in) :: epsfcn
    real(dp), dimension(n), intent(in) :: x
    real(dp), dimension(m), intent(in) :: fvec
    real(dp), dimension(ldfjac,n), intent(out) :: fjac
    real(dp), dimension(m) :: wa
    !external fcn
    class(multi_vfunctor), intent(in) :: fcn

    ! local variables
    integer :: i,j
    real(dp) :: eps,epsmch,h,temp
    real(dp), dimension(n) :: xcopy

    ! create a copy of x
    xcopy = x

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    eps = dsqrt(dmax1(epsfcn,epsmch))
    do j = 1,n
        temp = xcopy(j)
        !h = eps*dabs(temp)
        !if (h == zero) then
        !    h = eps
        !end if
        h = eps
        xcopy(j) = temp + h
        !call fcn(m,n,xcopy,wa)
        call fcn%evaluate(xcopy,wa)
        xcopy(j) = temp
        do i = 1,m
            fjac(i,j) = (wa(i) - fvec(i))/h
        end do
    end do

    end subroutine fdjac2

    !     **********
    !
    !     subroutine qform
    !
    !     This subroutine proceeds from the computed qr factorization of
    !     an m by n matrix a to accumulate the m by m orthogonal matrix
    !     q from its factored form.
    !
    !     The subroutine statement is
    !
    !       subroutine qform(m,n,q,ldq,wa)
    !
    !     where
    !
    !       m is a positive integer input variable set to the number
    !         of rows of a and the order of q.
    !
    !       n is a positive integer input variable set to the number
    !         of columns of a.
    !
    !       q is an m by m array. on input the full lower trapezoid in
    !         the first min(m,n) columns of q contains the factored form.
    !         on output q has been accumulated into a square matrix.
    !
    !       ldq is a positive integer input variable not less than m
    !         which specifies the leading dimension of the array q.
    !
    !       wa is a work array of length m.
    !
    !     subprograms called
    !
    !       fortran-supplied ... min0
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine qform(m,n,q,ldq,wa)
    integer, intent(in) :: m,n,ldq
    real(dp), dimension(ldq,m), intent(inout) :: q
    real(dp), dimension(m), intent(inout) :: wa

    ! local variables
    integer :: i,j,jm1,k,l,minmn,np1
    real(dp) :: one,sum_val,temp,zero
    data one,zero /1.0d0,0.0d0/

    ! zero out upper triangle of q in the first min(m,n) columns.
    minmn = min0(m,n)
    if (minmn >= 2) then
        do j = 2,minmn
            jm1 = j - 1
            do i = 1,jm1
                q(i,j) = zero
            end do
        end do
    end if

    ! initialize remaining columns to those of the identity matrix.
    np1 = n + 1
    if (m >= np1) then
        do j = np1,m
            do i = 1,m
                q(i,j) = zero
            end do
            q(j,j) = one
        end do
    end if

    ! accumulate q from its factored form.
    do l = 1,minmn
        k = minmn - l + 1
        do i = k,m
            wa(i) = q(i,k)
            q(i,k) = zero
        end do
        q(k,k) = one
        if (wa(k) /= zero) then
            do j = k,m
                sum_val = zero
                do i = k,m
                    sum_val = sum_val + q(i,j)*wa(i)
                end do
                temp = sum_val/wa(k)
                do i = k,m
                    q(i,j) = q(i,j) - temp*wa(i)
                end do
            end do
        end if
    end do

    end subroutine qform

    !     **********
    !
    !     subroutine qrfac
    !
    !     This subroutine uses householder transformations with column
    !     pivoting (optional) to compute a qr factorization of the
    !     m by n matrix a. That is, qrfac determines an orthogonal
    !     matrix q, a permutation matrix p, and an upper trapezoidal
    !     matrix r with diagonal elements of nonincreasing magnitude,
    !     such that a*p = q*r. The householder transformation for
    !     column k, k = 1,2,...,min(m,n), is of the form
    !
    !                           t
    !           i - (1/u(k))*u*u
    !
    !     where u has zeros in the first k-1 positions. The form of
    !     this transformation and the method of pivoting first
    !     appeared in the corresponding linpack subroutine.
    !
    !     The subroutine statement is
    !
    !       subroutine qrfac(m,n,a,lda,pivot,ipvt,lipvt,rdiag,acnorm,wa)
    !
    !     where
    !
    !       m is a positive integer input variable set to the number
    !         of rows of a.
    !
    !       n is a positive integer input variable set to the number
    !         of columns of a.
    !
    !       a is an m by n array. on input a contains the matrix for
    !         which the qr factorization is to be computed. On output
    !         the strict upper trapezoidal part of a contains the strict
    !         upper trapezoidal part of r, and the lower trapezoidal
    !         part of a contains a factored form of q (the non-trivial
    !         elements of the u vectors described above).
    !
    !       lda is a positive integer input variable not less than m
    !         which specifies the leading dimension of the array a.
    !
    !       pivot is a logical input variable. If pivot is set true,
    !         then column pivoting is enforced. If pivot is set false,
    !         then no column pivoting is done.
    !
    !       ipvt is an integer output array of length lipvt. ipvt
    !         defines the permutation matrix p such that a*p = q*r.
    !         column j of p is column ipvt(j) of the identity matrix.
    !         If pivot is false, ipvt is not referenced.
    !
    !       lipvt is a positive integer input variable. If pivot is false,
    !         then lipvt may be as small as 1. If pivot is true, then
    !         lipvt must be at least n.
    !
    !       rdiag is an output array of length n which contains the
    !         diagonal elements of r.
    !
    !       acnorm is an output array of length n which contains the
    !         norms of the corresponding columns of the input matrix a.
    !         If this information is not needed, then acnorm can coincide
    !         with rdiag.
    !
    !       wa is a work array of length n. if pivot is false, then wa
    !         can coincide with rdiag.
    !
    !     subprograms called
    !
    !       minpack-supplied ... dpmpar,enorm
    !
    !       fortran-supplied ... dmax1,dsqrt,min0
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine qrfac(m,n,a,lda,pivot,ipvt,lipvt,rdiag,acnorm,wa)
    integer, intent(in) :: m,n,lda,lipvt
    integer, dimension(lipvt), intent(out) :: ipvt
    logical, intent(in) :: pivot
    real(dp), dimension(lda,n), intent(inout) :: a
    real(dp), dimension(n), intent(out) :: rdiag, acnorm
    real(dp), dimension(n), intent(inout) :: wa

    ! local variables
    integer :: i,j,jp1,k,kmax,minmn
    real(dp) :: ajnorm,epsmch,one,p05,sum_val,temp,zero
    !real(dp) dpmpar,enorm
    data one,p05,zero /1.0d0,5.0d-2,0.0d0/

    ! epsmch is the machine precision.
    !epsmch = dpmpar(1)
    epsmch = epsilon(epsmch)

    ! compute the initial column norms and initialize several arrays.
    do j = 1,n
        acnorm(j) = enorm(m,a(1,j))
        rdiag(j) = acnorm(j)
        wa(j) = rdiag(j)
        if (pivot) then
            ipvt(j) = j
        end if
    end do

    ! reduce a to r with householder transformations.
    minmn = min0(m,n)
    do j = 1,minmn

        if (pivot) then

            ! bring the column of largest norm into the pivot position.
            kmax = j
            do k = j,n
                if (rdiag(k) > rdiag(kmax)) then
                    kmax = k
                end if
            end do

            if (kmax /= j) then
                do i = 1,m
                    temp = a(i,j)
                    a(i,j) = a(i,kmax)
                    a(i,kmax) = temp
                end do
                rdiag(kmax) = rdiag(j)
                wa(kmax) = wa(j)
                k = ipvt(j)
                ipvt(j) = ipvt(kmax)
                ipvt(kmax) = k
            end if
        end if

        ! compute the householder transformation to reduce the
        ! j-th column of a to a multiple of the j-th unit vector.
        ajnorm = enorm(m-j+1,a(j,j))
        if (ajnorm /= zero) then

            if (a(j,j) < zero) then
                ajnorm = -ajnorm
            end if
            do i = j,m
                a(i,j) = a(i,j)/ajnorm
            end do
            a(j,j) = a(j,j) + one

            ! apply the transformation to the remaining columns
            ! and update the norms.
            jp1 = j + 1
            if (n >= jp1) then
                do k = jp1,n
                    sum_val = zero
                    do i = j,m
                        sum_val = sum_val + a(i,j)*a(i,k)
                    end do
                    temp = sum_val/a(j,j)
                    do i = j,m
                        a(i,k) = a(i,k) - temp*a(i,j)
                    end do

                    if (pivot .and. rdiag(k) /= zero) then
                        temp = a(j,k)/rdiag(k)
                        rdiag(k) = rdiag(k)*dsqrt(dmax1(zero,one-temp**2))
                        if (p05*(rdiag(k)/wa(k))**2 <= epsmch) then
                            rdiag(k) = enorm(m-j,a(jp1,k))
                            wa(k) = rdiag(k)
                        end if
                    end if

                end do
            end if
        end if

        rdiag(j) = -ajnorm
    end do


    end subroutine qrfac

    !     **********
    !
    !     subroutine qrsolv
    !
    !     Given an m by n matrix a, an n by n diagonal matrix d,
    !     and an m-vector b, the problem is to determine an x which
    !     solves the system
    !
    !           a*x = b ,     d*x = 0 ,
    !
    !     in the least squares sense.
    !
    !     This subroutine completes the solution of the problem
    !     if it is provided with the necessary information from the
    !     qr factorization, with column pivoting, of a. that is, if
    !     a*p = q*r, where p is a permutation matrix, q has orthogonal
    !     columns, and r is an upper triangular matrix with diagonal
    !     elements of nonincreasing magnitude, then qrsolv expects
    !     the full upper triangle of r, the permutation matrix p,
    !     and the first n components of (q transpose)*b. the system
    !     a*x = b, d*x = 0, is then equivalent to
    !
    !                  t       t
    !           r*z = q *b ,  p *d*p*z = 0 ,
    !
    !     where x = p*z. if this system does not have full rank,
    !     then a least squares solution is obtained. On output qrsolv
    !     also provides an upper triangular matrix s such that
    !
    !            t   t               t
    !           p *(a *a + d*d)*p = s *s .
    !
    !     s is computed within qrsolv and may be of separate interest.
    !
    !     the subroutine statement is
    !
    !       subroutine qrsolv(n,r,ldr,ipvt,diag,qtb,x,sdiag,wa)
    !
    !     where
    !
    !       n is a positive integer input variable set to the order of r.
    !
    !       r is an n by n array. on input the full upper triangle
    !         must contain the full upper triangle of the matrix r.
    !         On output the full upper triangle is unaltered, and the
    !         strict lower triangle contains the strict upper triangle
    !         (transposed) of the upper triangular matrix s.
    !
    !       ldr is a positive integer input variable not less than n
    !         which specifies the leading dimension of the array r.
    !
    !       ipvt is an integer input array of length n which defines the
    !         permutation matrix p such that a*p = q*r. Column j of p
    !         is column ipvt(j) of the identity matrix.
    !
    !       diag is an input array of length n which must contain the
    !         diagonal elements of the matrix d.
    !
    !       qtb is an input array of length n which must contain the first
    !         n elements of the vector (q transpose)*b.
    !
    !       x is an output array of length n which contains the least
    !         squares solution of the system a*x = b, d*x = 0.
    !
    !       sdiag is an output array of length n which contains the
    !         diagonal elements of the upper triangular matrix s.
    !
    !       wa is a work array of length n.
    !
    !     subprograms called
    !
    !       fortran-supplied ... dabs,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine qrsolv(n,r,ldr,ipvt,diag,qtb,x,sdiag,wa)
    integer, intent(in) :: n,ldr
    integer, dimension(n), intent(in) :: ipvt
    real(dp), dimension(ldr,n), intent(inout) :: r
    real(dp), dimension(n), intent(in) :: diag, qtb
    real(dp), dimension(n), intent(out) :: x, sdiag
    real(dp), dimension(n), intent(inout) :: wa

    ! local variables
    integer :: i,j,jp1,k,kp1,l,nsing
    real(dp) :: cos_val,cotan_val,p5,p25,qtbpj,sin_val,sum_val,tan_val,temp,zero
    data p5,p25,zero /5.0d-1,2.5d-1,0.0d0/

    ! copy r and (q transpose)*b to preserve input and initialize s.
    ! in particular, save the diagonal elements of r in x.
    do j = 1,n
        do i = j,n
            r(i,j) = r(j,i)
        end do
        x(j) = r(j,j)
        wa(j) = qtb(j)
    end do

    ! eliminate the diagonal matrix d using a givens rotation.
    do j = 1,n

        ! prepare the row of d to be eliminated, locating the
        ! diagonal element using p from the qr factorization.
        l = ipvt(j)
        if (diag(l) /= zero) then
            do k = j,n
                sdiag(k) = zero
            end do
            sdiag(j) = diag(l)

            ! the transformations to eliminate the row of d
            ! modify only a single element of (q transpose)*b
            ! beyond the first n, which is initially zero.
            qtbpj = zero
            do k = j,n

                ! determine a givens rotation which eliminates the
                ! appropriate element in the current row of d.
                if (sdiag(k) /= zero) then
                    if (dabs(r(k,k)) >= dabs(sdiag(k))) then
                        tan_val = sdiag(k)/r(k,k)
                        cos_val = p5/dsqrt(p25+p25*tan_val**2)
                        sin_val = cos_val*tan_val
                    else
                        cotan_val = r(k,k)/sdiag(k)
                        sin_val = p5/dsqrt(p25+p25*cotan_val**2)
                        cos_val = sin_val*cotan_val
                    end if

                    ! compute the modified diagonal element of r and
                    ! the modified element of ((q transpose)*b,0).
                    r(k,k) = cos_val*r(k,k) + sin_val*sdiag(k)
                    temp = cos_val*wa(k) + sin_val*qtbpj
                    qtbpj = -sin_val*wa(k) + cos_val*qtbpj
                    wa(k) = temp

                    ! accumulate the tranformation in the row of s.
                    kp1 = k + 1
                    if (n >= kp1) then
                        do i = kp1,n
                            temp = cos_val*r(i,k) + sin_val*sdiag(i)
                            sdiag(i) = -sin_val*r(i,k) + cos_val*sdiag(i)
                            r(i,k) = temp
                        end do
                    end if
                end if
            end do
        end if

        ! store the diagonal element of s and restore
        ! the corresponding diagonal element of r.
        sdiag(j) = r(j,j)
        r(j,j) = x(j)

    end do

    ! solve the triangular system for z. if the system is
    ! singular, then obtain a least squares solution.
    nsing = n
    do j = 1,n
        if (sdiag(j) == zero .and. nsing == n) then
            nsing = j - 1
        end if
        if (nsing < n) then
            wa(j) = zero
        end if
    end do

    if (nsing >= 1) then
        do k = 1,nsing
            j = nsing - k + 1
            sum_val = zero
            jp1 = j + 1
            if (nsing >= jp1) then
                do i = jp1,nsing
                    sum_val = sum_val + r(i,j)*wa(i)
                end do
            end if
            wa(j) = (wa(j) - sum_val)/sdiag(j)
        end do
    end if

    ! permute the components of z back to components of x.
    do j = 1,n
        l = ipvt(j)
        x(l) = wa(j)
    end do

    end subroutine qrsolv

    !     **********
    !
    !     subroutine r1mpyq
    !
    !     Given an m by n matrix a, this subroutine computes a*q where
    !     q is the product of 2*(n - 1) transformations
    !
    !           gv(n-1)*...*gv(1)*gw(1)*...*gw(n-1)
    !
    !     and gv(i), gw(i) are givens rotations in the (i,n) plane which
    !     eliminate elements in the i-th and n-th planes, respectively.
    !     q itself is not given, rather the information to recover the
    !     gv, gw rotations is supplied.
    !
    !     The subroutine statement is
    !
    !       subroutine r1mpyq(m,n,a,lda,v,w)
    !
    !     where
    !
    !       m is a positive integer input variable set to the number
    !         of rows of a.
    !
    !       n is a positive integer input variable set to the number
    !         of columns of a.
    !
    !       a is an m by n array. On input a must contain the matrix
    !         to be postmultiplied by the orthogonal matrix q
    !         described above. on output a*q has replaced a.
    !
    !       lda is a positive integer input variable not less than m
    !         which specifies the leading dimension of the array a.
    !
    !       v is an input array of length n. v(i) must contain the
    !         information necessary to recover the givens rotation gv(i)
    !         described above.
    !
    !       w is an input array of length n. w(i) must contain the
    !         information necessary to recover the givens rotation gw(i)
    !         described above.
    !
    !     subroutines called
    !
    !       fortran-supplied ... dabs,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine r1mpyq(m,n,a,lda,v,w)
    integer, intent(in) :: m,n,lda
    real(dp), dimension(lda,n), intent(inout) :: a
    real(dp), dimension(n), intent(in) :: v, w

    ! local variables
    integer :: i,j,nmj,nm1
    real(dp) :: cos_val,one,sin_val,temp
    data one /1.0d0/

    ! apply the first set of givens rotations to a.
    nm1 = n - 1
    if (nm1 >= 1) then
        do nmj = 1,nm1
            j = n - nmj
            if (dabs(v(j)) > one) then
                cos_val = one/v(j)
                sin_val = dsqrt(one-cos_val**2)
            else
                sin_val = v(j)
                cos_val = dsqrt(one-sin_val**2)
            end if

            do i = 1,m
                temp = cos_val*a(i,j) - sin_val*a(i,n)
                a(i,n) = sin_val*a(i,j) + cos_val*a(i,n)
                a(i,j) = temp
            end do
        end do

        ! apply the second set of givens rotations to a
        do j = 1,nm1
            if (dabs(w(j)) > one) then
                cos_val = one/w(j)
                sin_val = dsqrt(one-cos_val**2)
            else
                sin_val = w(j)
                cos_val = dsqrt(one-sin_val**2)
            end if

            do i = 1,m
                temp = cos_val*a(i,j) + sin_val*a(i,n)
                a(i,n) = -sin_val*a(i,j) + cos_val*a(i,n)
                a(i,j) = temp
            end do
        end do
    end if

    end subroutine r1mpyq

    !     **********
    !
    !     subroutine r1updt
    !
    !     Given an m by n lower trapezoidal matrix s, an m-vector u,
    !     and an n-vector v, the problem is to determine an
    !     orthogonal matrix q such that
    !
    !                   t
    !           (s + u*v )*q
    !
    !     is again lower trapezoidal.
    !
    !     This subroutine determines q as the product of 2*(n - 1)
    !     transformations
    !
    !           gv(n-1)*...*gv(1)*gw(1)*...*gw(n-1)
    !
    !     where gv(i), gw(i) are givens rotations in the (i,n) plane
    !     which eliminate elements in the i-th and n-th planes,
    !     respectively. q itself is not accumulated, rather the
    !     information to recover the gv, gw rotations is returned.
    !
    !     The subroutine statement is
    !
    !       subroutine r1updt(m,n,s,ls,u,v,w,sing)
    !
    !     where
    !
    !       m is a positive integer input variable set to the number
    !         of rows of s.
    !
    !       n is a positive integer input variable set to the number
    !         of columns of s. n must not exceed m.
    !
    !       s is an array of length ls. On input s must contain the lower
    !         trapezoidal matrix s stored by columns. On output s contains
    !         the lower trapezoidal matrix produced as described above.
    !
    !       ls is a positive integer input variable not less than
    !         (n*(2*m-n+1))/2.
    !
    !       u is an input array of length m which must contain the
    !         vector u.
    !
    !       v is an array of length n. On input v must contain the vector
    !         v. On output v(i) contains the information necessary to
    !         recover the givens rotation gv(i) described above.
    !
    !       w is an output array of length m. w(i) contains information
    !         necessary to recover the givens rotation gw(i) described
    !         above.
    !
    !       sing is a logical output variable. sing is set true if any
    !         of the diagonal elements of the output s are zero. Otherwise
    !         sing is set false.
    !
    !     subprograms called
    !
    !       minpack-supplied ... dpmpar
    !
    !       fortran-supplied ... dabs,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more,
    !     john l. nazareth
    !
    !     **********
    subroutine r1updt(m,n,s,ls,u,v,w,sing)
    integer, intent(in) :: m,n,ls
    logical, intent(out) :: sing
    real(dp), dimension(ls), intent(inout) :: s
    real(dp), dimension(m), intent(in) :: u
    real(dp), dimension(n), intent(inout) :: v
    real(dp), dimension(m), intent(out) :: w

    ! local variables
    integer :: i,j,jj,l,nmj,nm1
    real(dp) :: cos_val,cotan_val,giant,one,p5,p25,sin_val,tan_val,tau,temp,zero
    data one,p5,p25,zero /1.0d0,5.0d-1,2.5d-1,0.0d0/

    ! giant is the largest magnitude.
    !giant = dpmpar(3)
    giant = huge(giant)

    ! initialize the diagonal element pointer.
    jj = (n*(2*m - n + 1))/2 - (m - n)

    ! move the nontrivial part of the last column of s into w.
    l = jj
    do i = n,m
        w(i) = s(l)
        l = l + 1
    end do

    ! rotate the vector v into a multiple of the n-th unit vector
    ! in such a way that a spike is introduced into w.
    nm1 = n - 1
    if (nm1 >= 1) then
        do nmj = 1,nm1
            j = n - nmj
            jj = jj - (m - j + 1)
            w(j) = zero

            if (v(j) /= zero) then

                ! determine a givens rotation which eliminates the
                ! j-th element of v.
                if (dabs(v(n)) >= dabs(v(j))) then
                    tan_val = v(j)/v(n)
                    cos_val = p5/dsqrt(p25+p25*tan_val**2)
                    sin_val = cos_val*tan_val
                    tau     = sin_val
                else
                    cotan_val = v(n)/v(j)
                    sin_val   = p5/dsqrt(p25+p25*cotan_val**2)
                    cos_val   = sin_val*cotan_val
                    tau       = one
                    if (dabs(cos_val)*giant > one) then
                        tau = one/cos_val
                    end if
                end if

                ! apply the transformation to v and store the information
                ! necessary to recover the givens rotation.
                v(n) = sin_val*v(j) + cos_val*v(n)
                v(j) = tau

                ! apply the transformation to s and extend the spike in w.
                l = jj
                do i = j,m
                    temp = cos_val*s(l) - sin_val*w(i)
                    w(i) = sin_val*s(l) + cos_val*w(i)
                    s(l) = temp
                    l = l + 1
                end do
            end if

        end do

    end if

    ! add the spike from the rank 1 update to w.
    do i = 1,m
        w(i) = w(i) + v(n)*u(i)
    end do

    ! eliminate the spike.
    sing = .false.
    if (nm1 >= 1) then
        do j = 1,nm1
            if (w(j) /= zero) then
                ! determine a givens rotation which eliminates the
                ! j-th element of the spike.
                if (dabs(s(jj)) >= dabs(w(j))) then
                    tan_val = w(j)/s(jj)
                    cos_val = p5/dsqrt(p25+p25*tan_val**2)
                    sin_val = cos_val*tan_val
                    tau     = sin_val
                else
                    cotan_val = s(jj)/w(j)
                    sin_val   = p5/dsqrt(p25+p25*cotan_val**2)
                    cos_val   = sin_val*cotan_val
                    tau = one
                    if (dabs(cos_val)*giant > one) then
                        tau = one/cos_val
                    end if
                end if

                ! apply the transformation to s and reduce the spike in w.
                l = jj
                do i = j, m
                    temp = cos_val*s(l) + sin_val*w(i)
                    w(i) = -sin_val*s(l) + cos_val*w(i)
                    s(l) = temp
                    l = l + 1
                end do

                ! store the information necessary to recover the
                ! givens rotation.
                w(j) = tau
            end if

            ! test for zero diagonal elements in the output s.
            if (s(jj) == zero) then
                sing = .true.
            end if
            jj = jj + (m - j + 1)
        end do

    end if

    ! move w back into the last column of the output s.
    l = jj
    do i = n,m
        s(l) = w(i)
        l = l + 1
    end do

    if (s(jj) == zero) then
        sing = .true.
    end if

    end subroutine r1updt

    !     **********
    !
    !     subroutine lmpar
    !
    !     Given an m by n matrix a, an n by n nonsingular diagonal
    !     matrix d, an m-vector b, and a positive number delta,
    !     the problem is to determine a value for the parameter
    !     par such that if x solves the system
    !
    !           a*x = b ,     sqrt(par)*d*x = 0 ,
    !
    !     in the least squares sense, and dxnorm is the euclidean
    !     norm of d*x, then either par is zero and
    !
    !           (dxnorm-delta) <= 0.1*delta ,
    !
    !     or par is positive and
    !
    !           abs(dxnorm-delta) <= 0.1*delta .
    !
    !     This subroutine completes the solution of the problem
    !     if it is provided with the necessary information from the
    !     qr factorization, with column pivoting, of a. That is, if
    !     a*p = q*r, where p is a permutation matrix, q has orthogonal
    !     columns, and r is an upper triangular matrix with diagonal
    !     elements of nonincreasing magnitude, then lmpar expects
    !     the full upper triangle of r, the permutation matrix p,
    !     and the first n components of (q transpose)*b. On output
    !     lmpar also provides an upper triangular matrix s such that
    !
    !            t   t                   t
    !           p *(a *a + par*d*d)*p = s *s .
    !
    !     s is employed within lmpar and may be of separate interest.
    !
    !     Only a few iterations are generally needed for convergence
    !     of the algorithm. If, however, the limit of 10 iterations
    !     is reached, then the output par will contain the best
    !     value obtained so far.
    !
    !     the subroutine statement is
    !
    !       subroutine lmpar(n,r,ldr,ipvt,diag,qtb,delta,par,x,sdiag,
    !                        wa1,wa2)
    !
    !     where
    !
    !       n is a positive integer input variable set to the order of r.
    !
    !       r is an n by n array. on input the full upper triangle
    !         must contain the full upper triangle of the matrix r.
    !         On output the full upper triangle is unaltered, and the
    !         strict lower triangle contains the strict upper triangle
    !         (transposed) of the upper triangular matrix s.
    !
    !       ldr is a positive integer input variable not less than n
    !         which specifies the leading dimension of the array r.
    !
    !       ipvt is an integer input array of length n which defines the
    !         permutation matrix p such that a*p = q*r. Column j of p
    !         is column ipvt(j) of the identity matrix.
    !
    !       diag is an input array of length n which must contain the
    !         diagonal elements of the matrix d.
    !
    !       qtb is an input array of length n which must contain the first
    !         n elements of the vector (q transpose)*b.
    !
    !       delta is a positive input variable which specifies an upper
    !         bound on the euclidean norm of d*x.
    !
    !       par is a nonnegative variable. On input par contains an
    !         initial estimate of the levenberg-marquardt parameter.
    !         On output par contains the final estimate.
    !
    !       x is an output array of length n which contains the least
    !         squares solution of the system a*x = b, sqrt(par)*d*x = 0,
    !         for the output par.
    !
    !       sdiag is an output array of length n which contains the
    !         diagonal elements of the upper triangular matrix s.
    !
    !       wa1 and wa2 are work arrays of length n.
    !
    !     subprograms called
    !
    !       minpack-supplied ... dpmpar,enorm,qrsolv
    !
    !       fortran-supplied ... dabs,dmax1,dmin1,dsqrt
    !
    !     argonne national laboratory. minpack project. march 1980.
    !     burton s. garbow, kenneth e. hillstrom, jorge j. more
    !
    !     **********
    subroutine lmpar(n,r,ldr,ipvt,diag,qtb,delta,par,x,sdiag,wa1,wa2)
    integer, intent(in) :: n,ldr
    integer, dimension(n), intent(in) :: ipvt
    real(dp), intent(in) :: delta
    real(dp), intent(inout) :: par
    real(dp), dimension(ldr,n), intent(inout) :: r
    real(dp), dimension(n), intent(in) :: diag,qtb
    real(dp), dimension(n), intent(out) :: x,sdiag
    real(dp), dimension(n), intent(inout) :: wa1, wa2

    ! local variables
    integer :: i,iter,j,jm1,jp1,k,l,nsing
    real(dp) :: dxnorm,dwarf,fp,gnorm,parc,parl,paru,p1,p001
    real(dp) :: sum_val,temp,zero
    data p1,p001,zero /1.0d-1,1.0d-3,0.0d0/

    ! dwarf is the smallest positive magnitude.
    !dwarf = dpmpar(2)
    dwarf = tiny(dwarf)

    ! compute and store in x the gauss-newton direction. if the
    ! jacobian is rank-deficient, obtain a least squares solution.
    nsing = n
    do j = 1,n
        wa1(j) = qtb(j)
        if (r(j,j) == zero .and. nsing == n) then
            nsing = j - 1
        end if
        if (nsing < n) then
            wa1(j) = zero
        end if
    end do

    if (nsing >= 1) then
        do k = 1,nsing
            j = nsing - k + 1
            wa1(j) = wa1(j)/r(j,j)
            temp = wa1(j)
            jm1 = j - 1
            if (jm1 >= 1) then
                do i = 1,jm1
                    wa1(i) = wa1(i) - r(i,j)*temp
                end do
            end if
        end do
    end if

    do j = 1,n
        l = ipvt(j)
        x(l) = wa1(j)
    end do

    ! initialize the iteration counter.
    ! evaluate the function at the origin, and test
    ! for acceptance of the gauss-newton direction.
    iter = 0
    do j = 1,n
        wa2(j) = diag(j)*x(j)
    end do
    dxnorm = enorm(n,wa2)
    fp = dxnorm - delta

    if (fp > p1*delta) then

        ! if the jacobian is not rank deficient, the newton
        ! step provides a lower bound, parl, for the zero of
        ! the function. otherwise set this bound to zero.
        parl = zero
        if (nsing >= n) then
            do j = 1,n
                l = ipvt(j)
                wa1(j) = diag(l)*(wa2(l)/dxnorm)
            end do
            do j = 1,n
                sum_val = zero
                jm1 = j - 1
                if (jm1 >= 1) then
                    do i = 1,jm1
                        sum_val = sum_val + r(i,j)*wa1(i)
                    end do
                end if
                wa1(j) = (wa1(j) - sum_val)/r(j,j)
            end do
            temp = enorm(n,wa1)
            parl = ((fp/delta)/temp)/temp
        end if

        ! calculate an upper bound, paru, for the zero of the function.
        do j = 1,n
            sum_val = zero
            do i = 1,j
                sum_val = sum_val + r(i,j)*qtb(i)
            end do
            l = ipvt(j)
            wa1(j) = sum_val/diag(l)
        end do
        gnorm = enorm(n,wa1)
        paru = gnorm/delta
        if (paru == zero) then
            paru = dwarf/dmin1(delta,p1)
        end if

        ! if the input par lies outside of the interval (parl,paru),
        ! set par to the closer endpoint.
        par = dmax1(par,parl)
        par = dmin1(par,paru)
        if (par == zero) then
            par = gnorm/dxnorm
        end if

        ! beginning of an iteration.
        !150 continue
        do while( .true. )
            iter = iter + 1

            ! evaluate the function at the current value of par.
            if (par == zero) then
                par = dmax1(dwarf,p001*paru)
            end if
            temp = dsqrt(par)
            do j = 1,n
                wa1(j) = temp*diag(j)
            end do
            call qrsolv(n,r,ldr,ipvt,wa1,qtb,x,sdiag,wa2)
            do j = 1,n
                wa2(j) = diag(j)*x(j)
            end do
            dxnorm = enorm(n,wa2)
            temp = fp
            fp = dxnorm - delta

            ! if the function is small enough, accept the current value
            ! of par. also test for the exceptional cases where parl
            ! is zero or the number of iterations has reached 10.
            if (dabs(fp) <= p1*delta .or. parl == zero .and. fp <= temp.and. temp < zero .or. iter == 10) then
                !go to 220
                exit
            end if

            ! compute the newton correction.
            do j = 1,n
                l = ipvt(j)
                wa1(j) = diag(l)*(wa2(l)/dxnorm)
            end do

            do j = 1,n
                wa1(j) = wa1(j)/sdiag(j)
                temp = wa1(j)
                jp1 = j + 1
                if (n >= jp1) then
                    do i = jp1,n
                        wa1(i) = wa1(i) - r(i,j)*temp
                    end do
                end if
            end do
            temp = enorm(n,wa1)
            parc = ((fp/delta)/temp)/temp

            ! depending on the sign of the function, update parl or paru.
            if (fp > zero) parl = dmax1(parl,par)
            if (fp < zero) paru = dmin1(paru,par)

            ! compute an improved estimate for par.
            par = dmax1(parl,par+parc)

            ! end of an iteration.
            !go to 150

        end do
    end if

    !220 continue

    ! termination.
    if (iter == 0) then
        par = zero
    end if

    end subroutine lmpar



    end module minpack

