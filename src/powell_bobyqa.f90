    ! This module contains Fortran 90 adaptation of
    ! numerical optimization routine written by
    ! Michael J. D. Powell:
    !
    ! BOBYQA - Bound Optimization BY Quadratic Approximation
    !          Minimizes a multi-variable function f(x)
    !          subject to bound constraints
    !          xl <= x <= xu
    !
    ! Adapted into Fortran 90 by Patrick Macnamara
    ! https://sites.google.com/site/pmacnama/

    module powell_bobyqa
    use function_types
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: bobyqa_main, bobyqa, bobyqa1, bobyqa2
    public :: bobyqa_noisy, bobyqa_noisy1, bobyqa_noisy2, bobyqa_noisy3

    contains

    !**************************************************************************
    ! function bobyqa
    !**************************************************************************
    ! main version
    function bobyqa(func,n,npt,x,xl,xu,rhobeg,rhoend,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend
    integer, intent(in) :: iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! set additional parameter
    real(dp), parameter :: rhofac = 0.1_dp      ! default for non-noisy problems
    real(dp), parameter :: deltafac = 0.5_dp    ! default for non-noisy problems
    real(dp), parameter :: gamma_dec = 0.5_dp   ! default for non-noisy problems

    real(dp) :: noise_level
    logical :: allow_restarts, restart_flag

    allow_restarts = .false. ! no restarts
    noise_level = 0.0_dp

    ! call BOBYQA
    f = bobyqa_main(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,allow_restarts,restart_flag,iprint,maxfun,eflag,nf)

    end function bobyqa

    !**************************************************************************
    ! function bobyqa1
    !**************************************************************************
    ! easier to use version
    function bobyqa1(func,n,x,xl,xu,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    !     This is an easier to use version of the BOBYQA function below.
    !     It seeks the least value of a function of many variables,
    !     by applying a trust region method that forms quadratic models by
    !     interpolation. There is usually some freedom in the interpolation
    !     conditions, which is taken up by minimizing the Frobenius norm of
    !     the change to the second derivative of the model, beginning with the
    !     zero matrix. The values of the variables are constrained by upper and
    !     lower bounds.
    !
    !     FUNC is the function to be minimized.  It is an object of type 
    !         multi_functor (defined in function_types.f90).
    !         All multi_functor objects have an "evaluate" routine which
    !         can be called to evaluate the function at x.
    !     N must be set to the number of variables and must be at least two.
    !     NPT is the number of interpolation conditions. Its value must be in
    !       the interval [N+2,(N+1)(N+2)/2]. Choices that exceed 2*N+1 are not
    !       recommended.
    !     Initial values of the variables must be set in X(1),X(2),...,X(N). They
    !       will be changed to the values that give the least calculated F.
    !     For I=1,2,...,N, XL(I) and XU(I) must provide the lower and upper
    !       bounds, respectively, on X(I). The construction of quadratic models
    !       requires XL(I) to be strictly less than XU(I) for each I. Further,
    !       the contribution to a model from changes to the I-th variable is
    !       damaged severely by rounding errors if XU(I)-XL(I) is too small.
    !     RHOBEG and RHOEND must be set to the initial and final values of a trust
    !       region radius, so both must be positive with RHOEND no greater than
    !       RHOBEG. Typically, RHOBEG should be about one tenth of the greatest
    !       expected change to a variable, while RHOEND should indicate the
    !       accuracy that is required in the final values of the variables. An
    !       error return occurs if any of the differences XU(I)-XL(I), I=1,...,N,
    !       is less than 2*RHOBEG.
    !     The value of IPRINT should be set to 0, 1, 2 or 3, which controls the
    !       amount of printing. Specifically, there is no output if IPRINT=0 and
    !       there is output only at the return if IPRINT=1. Otherwise, each new
    !       value of RHO is printed, with the best vector of variables so far and
    !       the corresponding value of the objective function. Further, each new
    !       value of F with its variables are output if IPRINT=3.
    !     MAXFUN must be set to an upper bound on the number of function calls.
    !     The array W will be used for working space. Its length must be at least
    !       (NPT+5)*(NPT+N)+3*N*(N+5)/2.  IT IS NOW SET INTERNALLY.
    !     EFLAG is the "exit flag".  On output it reports:
    !       -2, Return from BOBYQA because one of the differences XU(I)-XL(I) is less than 2*RHOBEG.
    !       -1, Return from BOBYQA because NPT is not in the required interval
    !        0, Return from BOBYQA because function has been called MAXFUN times.
    !        1, successful convergence
    !        2, Return from BOBYQA because of much cancellation in a denominator.
    !        3, Return from BOBYQA because a trust region step has failed to reduce Q. (430)
    !     NF is returned as the number of function evaluations
    !
    !     F the return value is F, the best function value
    !       if eflag < 0, F is -1 as the function was not computed

    integer :: npt, iprint,maxfun
    real(dp) :: rhobeg, rhoend

    npt = 2*n+1 ! suggested by NAG version
    rhobeg = 1.0d-1
    rhoend = 1.0d-6
    iprint = 0
    maxfun = 400*n

    ! call BOBYQA
    f = bobyqa(func,n,npt,x,xl,xu,rhobeg,rhoend,iprint,maxfun,eflag,nf)

    end function bobyqa1

    !**************************************************************************
    ! function bobyqa2
    !**************************************************************************
    function bobyqa2(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend, rhofac
    integer, intent(in) :: iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! set additional parameter
    real(dp), parameter :: deltafac = 0.5_dp    ! default for non-noisy problems
    real(dp), parameter :: gamma_dec = 0.5_dp   ! default for non-noisy problems

    real(dp) :: noise_level
    logical :: allow_restarts, restart_flag

    allow_restarts = .false. ! no restarts
    noise_level = 0.0_dp

    ! call BOBYQA
    f = bobyqa_main(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,allow_restarts,restart_flag,iprint,maxfun,eflag,nf)

    end function bobyqa2

    !**************************************************************************
    ! function bobyqa_noisy
    !**************************************************************************
    ! Modification of BOBYQA algorithm to handle noisy problems.
    ! More details in these papers:
    ! (1) Coralia Cartis, Jan Fiala, Benjamin Marteau and Lindon Roberts,
    !     "Improving the Flexibility and Robustness of Model-Based Derivative-Free
    !      Optimization Solvers", ACM Transactions on Mathematical Software, 45:3, 2019
    !      Preprint: https://arxiv.org/abs/1804.00154
    !      Publication: https://doi.org/10.1145/3338517
    ! (2) Coralia Cartis, Lindon Roberts and Olver Sheridan-Methven,
    !     "Escaping local minima with derivative free methods: a numerical investigation",
    !      Optimization, 2021
    !      Preprint: https://arxiv.org/abs/1812.11343
    !      Publication: https://doi.org/10.1080/02331934.2021.1883015
    ! This algorithm follows the approach of Py-BOBYQA, see 
    ! https://github.com/numericalalgorithmsgroup/pybobyqa
    ! This is also similar to E04JDF in NAG library
    ! https://www.nag.com/numeric/nl/nagdoc_latest/flhtml/e04/e04jdf.html
    !
    ! The algorithm is makes two modifications:
    ! (1) The user is allowed to set different parameters that govern the update
    !     of the trust region, allowing the trust region to be decreased more slowly.
    ! (2) Hard restarts will occur if all the function values in the model are within
    !     a noise level specified by the user.  Restarts are adaptive in the sense
    !     that the initial trust region size is increased by a constant factor if the
    !     previous restart failed to produce a reduction in the objective.
    ! Key Parameters:
    ! (1) NPT = Number of interpolation points
    !         Recommend (n+1)*(n+2)/2 for noisy problems, as this tends to produce a more
    !         robust solver for noisy problems.
    ! (2) Noise Level: restart triggered if all function values used in the 
    !         quadratic model are within this level
    ! (3) Max restarts: Maximum total number of restarts that can be performed
    ! (4) Max unsucc restarts: Maximum number of consecutive unsuccessful restarts
    !         that can be performed.
    ! (5) rhofac: This parameter controls how fast the trust region decreases.
    !         Default for non-noisy problems = 0.1, Py-BOBYQA value for noisy problems = 0.9
    !         This parameter is called alpha1 in Py-BOBYQA
    ! (6) deltafac: Another parameter which controls how fast the trust region decreases.
    !         Default for non-noisy problems = 0.5, Py-BOBQYA value for noisy problems = 0.95
    !         This parameter is called alpha2 in Py-BOBYQA
    ! (7) gamma_dec: Another parameter which controls how fast the trust region decreases.
    !         Default for non-noisy problems = 0.5, Py-BOBYQA value for noisy problems = 0.98
    !         This parameter is called gamma_dec in Py-BOBYQA
    function bobyqa_noisy(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,max_restarts,max_unsucc_restarts,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend, rhofac,deltafac,gamma_dec,noise_level
    integer, intent(in) :: max_restarts, max_unsucc_restarts, iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! local variables
    real(dp), dimension(n) :: xnew
    real(dp) :: fnew, rhobeg0
    integer :: nf0, num_restarts, num_unsucc_restarts
    logical :: allow_restarts, restart_flag

    if (noise_level < 0.0_dp) then
        print '(/4X,"Return from BOBYQA because NOISE_LEVEL < 0")'
        eflag = -5
        return
    end if

    ! initialize eflag = 1 (successful convergence)
    eflag = 1
    ! initialize number of function evaluations
    nf = 0
    ! initialize function value to -1.0
    f = -1.0d0

    ! further initializations
    num_restarts = 0
    num_unsucc_restarts = 0

    ! determine whether restarts allowed after first call to BOBYQA
    allow_restarts = num_restarts < max_restarts .and. num_unsucc_restarts < max_unsucc_restarts

    ! initial call to BOBYQA
    ! On Exit, BOBYQA will set restart_flag = true if restart needed
    f = bobyqa_main(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,noise_level,&
        allow_restarts,restart_flag,iprint,maxfun,eflag,nf0)
    nf = nf0
    xnew = x

    ! initialize size of trust region to use for future calls to BOBYQA
    rhobeg0 = rhobeg

    do while (restart_flag)

        if (iprint .ge. 1) then
            print '(/4X, "Restarting BOBYQA")'
        end if

        ! determine whether further restarts should be allowed
        ! allow_restarts = true if can do another restart after this call to bobyqa_main
        num_restarts = num_restarts + 1
        allow_restarts = num_restarts < max_restarts .and. num_unsucc_restarts < max_unsucc_restarts

        ! call BOBYQA
        fnew = bobyqa_main(func,n,npt,xnew,xl,xu,rhobeg0,rhoend,rhofac,deltafac,gamma_dec,noise_level,&
            allow_restarts,restart_flag,iprint,maxfun,eflag,nf0)
        nf = nf + nf0

        ! Check whether this restart was successful
        if (fnew < f) then
            num_unsucc_restarts = 0
        else
            ! restart unsuccessful
            num_unsucc_restarts = num_unsucc_restarts + 1

            ! Implement adaptive restarts as in Py-BOBYQA
            rhobeg0 = rhobeg0*1.1_dp
        end if

        ! update points
        f = fnew
        x = xnew

    end do

    if (iprint .ge. 1) then
        print '(/4X, "Number of restarts              = ", I6)', num_restarts
        print '(4X,  "Number of unsuccessful restarts = ", I6)', num_unsucc_restarts
    end if

    end function bobyqa_noisy

    !**************************************************************************
    ! function bobyqa_noisy1
    !**************************************************************************
    ! Easier to use version, algorithm modified to handle noisy problems.
    ! Uses the same parameters as Py-BOBYQA to update the trust region.
    function bobyqa_noisy1(func,n,npt,x,xl,xu,rhobeg,rhoend,&
        noise_level,max_restarts,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend, noise_level
    integer, intent(in) :: max_restarts, iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! defaults in BOBYQA:
    ! rhofac = 0.1, deltafac = 0.5, gamma_dec = 0.5
    ! defaults in Py-BOBYQA for noisy problems
    ! rhofac = 0.9, deltafac = 0.95, gamma_dec = 0.98
    real(dp), parameter :: rhofac = 0.90_dp
    real(dp), parameter :: deltafac = 0.95_dp
    real(dp), parameter :: gamma_dec = 0.98_dp

    integer :: max_unsucc_restarts

    ! set max # of unsucessful restarts to the maximum
    max_unsucc_restarts = max_restarts

    ! call main algorithm
    f = bobyqa_noisy(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,max_restarts,max_unsucc_restarts,iprint,maxfun,eflag,nf)

    end function bobyqa_noisy1

    !**************************************************************************
    ! function bobyqa_noisy2
    !**************************************************************************
    ! Easier to use version, algorithm modified to handle noisy problems
    ! Uses less agressive parameters to update the trust region.
    function bobyqa_noisy2(func,n,npt,x,xl,xu,rhobeg,rhoend,&
        noise_level,max_restarts,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend, noise_level
    integer, intent(in) :: max_restarts, iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! defaults in BOBYQA:
    ! rhofac = 0.1, deltafac = 0.5, gamma_dec = 0.5
    ! defaults in Py-BOBYQA for noisy problems
    ! rhofac = 0.9, deltafac = 0.95, gamma_dec = 0.98
    real(dp), parameter :: rhofac = 0.5_dp
    real(dp), parameter :: deltafac = 0.5_dp
    real(dp), parameter :: gamma_dec = 0.5_dp

    integer :: max_unsucc_restarts

    ! set max # of unsucessful restarts to the maximum
    max_unsucc_restarts = max_restarts

    ! call main algorithm
    f = bobyqa_noisy(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,max_restarts,max_unsucc_restarts,iprint,maxfun,eflag,nf)

    end function bobyqa_noisy2

    !**************************************************************************
    ! function bobyqa_noisy3
    !**************************************************************************
    ! Easier to use version, algorithm modified to handle noisy problems
    ! rhofac is allowed as an argument, but not deltafac and gamma_dec.
    function bobyqa_noisy3(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,&
        noise_level,max_restarts,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend, rhofac, noise_level
    integer, intent(in) :: max_restarts, iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! defaults in BOBYQA:
    ! rhofac = 0.1, deltafac = 0.5, gamma_dec = 0.5
    ! defaults in Py-BOBYQA for noisy problems
    ! rhofac = 0.9, deltafac = 0.95, gamma_dec = 0.98

    real(dp), parameter :: deltafac = 0.5_dp
    real(dp), parameter :: gamma_dec = 0.5_dp

    integer :: max_unsucc_restarts

    ! set max # of unsucessful restarts to the maximum
    max_unsucc_restarts = max_restarts

    ! call main algorithm
    f = bobyqa_noisy(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,max_restarts,max_unsucc_restarts,iprint,maxfun,eflag,nf)

    end function bobyqa_noisy3

    !**************************************************************************
    ! function bobyqa_main
    !**************************************************************************
    function bobyqa_main(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        noise_level,allow_restarts,restart_flag,iprint,maxfun,eflag,nf) result(f)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(in) :: rhobeg, rhoend, rhofac, deltafac, gamma_dec
    real(dp), intent(in) :: noise_level
    logical, intent(in) :: allow_restarts
    logical, intent(out) :: restart_flag
    integer, intent(in) :: iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    !     This function seeks the least value of a function of many variables,
    !     by applying a trust region method that forms quadrati! models by
    !     interpolation. There is usually some freedom in the interpolation
    !     conditions, which is taken up by minimizing the Frobenius norm of
    !     the change to the second derivative of the model, beginning with the
    !     zero matrix. The values of the variables are constrained by upper and
    !     lower bounds. 
    !
    !     FUNC is the function to be minimized.  It is an object of type 
    !         multi_functor (defined in function_types.f90).
    !         All multi_functor objects have an "evaluate" routine which
    !         can be called to evaluate the function at x.
    !     N must be set to the number of variables and must be at least two.
    !     NPT is the number of interpolation conditions. Its value must be in
    !       the interval [N+2,(N+1)(N+2)/2]. Choices that exceed 2*N+1 are not
    !       recommended.
    !     Initial values of the variables must be set in X(1),X(2),...,X(N). They
    !       will be changed to the values that give the least calculated F.
    !     For I=1,2,...,N, XL(I) and XU(I) must provide the lower and upper
    !       bounds, respectively, on X(I). The construction of quadrati! models
    !       requires XL(I) to be strictly less than XU(I) for each I. Further,
    !       the contribution to a model from changes to the I-th variable is
    !       damaged severely by rounding errors if XU(I)-XL(I) is too small.
    !     RHOBEG and RHOEND must be set to the initial and final values of a trust
    !       region radius, so both must be positive with RHOEND no greater than
    !       RHOBEG. Typically, RHOBEG should be about one tenth of the greatest
    !       expected change to a variable, while RHOEND should indicate the
    !       accuracy that is required in the final values of the variables. An
    !       error return occurs if any of the differences XU(I)-XL(I), I=1,...,N,
    !       is less than 2*RHOBEG.
    !     The value of IPRINT should be set to 0, 1, 2 or 3, which controls the
    !       amount of printing. Specifically, there is no output if IPRINT=0 and
    !       there is output only at the return if IPRINT=1. Otherwise, each new
    !       value of RHO is printed, with the best vector of variables so far and
    !       the corresponding value of the objective function. Further, each new
    !       value of F with its variables are output if IPRINT=3.
    !     MAXFUN must be set to an upper bound on the number of function calls.
    !     The array W will be used for working space. Its length must be at least
    !       (NPT+5)*(NPT+N)+3*N*(N+5)/2.  IT IS NOW SET INTERNALLY.
    !     EFLAG is the "exit flag".  On output it reports:
    !       -2, Return from BOBYQA because one of the differences XU(I)-XL(I) is less than 2*RHOBEG.
    !       -1, Return from BOBYQA because NPT is not in the required interval
    !        0, Return from BOBYQA because function has been called MAXFUN times.
    !        1, successful convergence
    !        2, Return from BOBYQA because of much cancellation in a denominator.
    !        3, Return from BOBYQA because a trust region step has failed to reduce Q. (430)
    !     NF is returned as the number of function evaluations
    !
    !     F the return value is F, the best function value
    !       if eflag < 0, F is -1 as the function was not computed

    !     This was the old way of passing the function to this routine:
    !     SUBROUTINE FUNC (N,X,F) has to be provided by the user. It must set
    !     F to the value of the objective function for the current values of the
    !     variables X(1),X(2),...,X(N), which are generated automatically in a
    !     way that satisfies the bounds given in XL and XU.

    !     Return if the value of NPT is unacceptable.

    real(dp) :: zero,temp
    integer :: np,ndim
    integer :: ixb,ixp,ifv,ixo,igo,ihq,ipq,ibmat,izmat,isl,isu,ixn,ixa,id,ivl,iw
    integer :: ixb_,ixp_,ifv_,ixo_,igo_,ihq_,ipq_,ibmat_,izmat_,isl_,isu_,ixn_,ixa_,id_,ivl_,iw_
    integer :: j,jsl,jsu

    ! workspace array
    !real(dp), dimension(:), allocatable :: w
    integer :: nwork

    ! make automatic array, for speed advantages
    ! more potential for stack overflow?
    real(dp), dimension( (npt+5)*(npt+n)+(3*n*(n+5))/2 ), target :: w
    real(dp), dimension(:,:), pointer :: xpt, bmat, zmat

    ! length of workspace array
    nwork = size(w)

    ! initialize eflag = 1 (successful convergence)
    eflag = 1
    ! initialize number of function evaluations
    nf = 0
    ! initialize function value to -1.0
    f = -1.0d0

    np=n+1
    if (npt < n+2 .or. npt > ((n+2)*np)/2) then
        print '(/4X,"Return from BOBYQA because NPT is not in the required interval")'
        eflag = -1
    elseif (rhofac >= 1.0d0 .or. rhofac <= 0.0d0) then
        print '(/4X,"Return from BOBYQA because RHOFAC is not in the required interval")'
        eflag = -2
    elseif (deltafac >= 1.0d0 .or. deltafac <= 0.0d0) then
        print '(/4X,"Return from BOBYQA because DELTAFAC is not in the required interval")'
        eflag = -3
    elseif (gamma_dec >= 1.0d0 .or. gamma_dec <= 0.0d0) then
        print '(/4X,"Return from BOBYQA because GAMMA_DEC is not in the required interval")'
        eflag = -4
    else

        ! allocate memory for workspace array
        !allocate( w(nwork) )

        !     Partition the working space array, so that different parts of it can
        !     be treated separately during the calculation of BOBYQB. The partition
        !     requires the first (NPT+2)*(NPT+N)+3*N*(N+5)/2 elements of W plus the
        !     space that is taken by the last array in the argument list of BOBYQB.

        ndim=npt+n

        ! Start points
        ixb=1
        ixp=ixb+n
        ifv=ixp+n*npt
        ixo=ifv+npt
        igo=ixo+n
        ihq=igo+n
        ipq=ihq+(n*np)/2
        ibmat=ipq+npt
        izmat=ibmat+ndim*n
        isl=izmat+npt*(npt-np)
        isu=isl+n
        ixn=isu+n
        ixa=ixn+n
        id=ixa+n
        ivl=id+n
        iw=ivl+ndim

        ! End points
        ixb_=ixp-1
        ixp_=ifv-1
        ifv_=ixo-1
        ixo_=igo-1
        igo_=ihq-1
        ihq_=ipq-1
        ipq_=ibmat-1
        ibmat_=izmat-1
        izmat_=isl-1
        isl_=isu-1
        isu_=ixn-1
        ixn_=ixa-1
        ixa_=id-1
        id_=ivl-1
        ivl_=iw-1
        iw_=nwork

        !     Return if there is insufficient space between the bounds. Modify the
        !     initial X if necessary in order to avoid conflicts between the bounds
        !     and the construction of the first quadratic model. The lower and upper
        !     bounds on moves from the updated X are set now, in the ISL and ISU
        !     partitions of W, in order to provide useful and exact information about
        !     components of X that become within distance RHOBEG from their bounds.

        zero=0.0d0
        do j=1,n
            temp=xu(j)-xl(j)
            if (temp < rhobeg+rhobeg) then
                print '(/4X,"Return from BOBYQA because one of the differences XU(I)-XL(I)"/6X," is less than 2*RHOBEG.")'
                eflag = -2
                return
            end if
            jsl=isl+j-1
            jsu=jsl+n
            w(jsl)=xl(j)-x(j)
            w(jsu)=xu(j)-x(j)
            if (w(jsl) >= -rhobeg) then
                if (w(jsl) >= zero) then
                    x(j)=xl(j)
                    w(jsl)=zero
                    w(jsu)=temp
                else
                    x(j)=xl(j)+rhobeg
                    w(jsl)=-rhobeg
                    w(jsu)=dmax1(xu(j)-x(j),rhobeg)
                end if
            else if (w(jsu) <= rhobeg) then
                if (w(jsu) <= zero) then
                    x(j)=xu(j)
                    w(jsl)=-temp
                    w(jsu)=zero
                else
                    x(j)=xu(j)-rhobeg
                    w(jsl)=dmin1(xl(j)-x(j),-rhobeg)
                    w(jsu)=rhobeg
                end if
            end if
        end do

        ! create 2d views of subsets of w
        xpt(1:npt,1:n)       => w(ixp:ixp_)
        bmat(1:ndim,1:n)     => w(ibmat:ibmat_)
        zmat(1:npt,1:npt-np) => w(izmat:izmat_)

        !     Make the call of BOBYQB.
        call bobyqb(func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
            iprint,maxfun,eflag,nf,f,noise_level,allow_restarts,restart_flag, &
            w(ixb:ixb_),xpt,w(ifv:ifv_),w(ixo:ixo_),w(igo:igo_),w(ihq:ihq_),w(ipq:ipq_),bmat,zmat,&
            ndim,w(isl:isl_),w(isu:isu_),w(ixn:ixn_),w(ixa:ixa_),w(id:id_),w(ivl:ivl_),w(iw:iw_))

    end if


    return

    end function bobyqa_main

    !**************************************************************************
    ! subroutine bobyqb
    !**************************************************************************
    subroutine bobyqb (func,n,npt,x,xl,xu,rhobeg,rhoend,rhofac,deltafac,gamma_dec,&
        iprint,maxfun,eflag,nf,f,noise_level,allow_restarts,restart_flag, &
        xbase,xpt,fval,xopt,gopt,hq,pq,bmat,zmat,ndim,sl,su,xnew,xalt,d,vlag,w)

    class(multi_functor), intent(in) :: func
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout) :: x(:)
    real(dp), intent(in) :: xl(:)
    real(dp), intent(in) :: xu(:)
    real(dp), intent(in) :: rhobeg
    real(dp), intent(in) :: rhoend
    real(dp), intent(in) :: rhofac ! added by Patrick Macnamara
    real(dp), intent(in) :: deltafac ! added by Patrick Macnamara
    real(dp), intent(in) :: gamma_dec ! added by Patrick Macnamara
    integer, intent(in) :: iprint
    integer, intent(in) :: maxfun
    integer, intent(out) :: eflag
    integer, intent(out) :: nf
    real(dp), intent(out) :: f
    real(dp), intent(in) :: noise_level
    logical, intent(in) :: allow_restarts
    logical, intent(out) :: restart_flag
    real(dp) :: xbase(:)
    real(dp) :: xpt(:,:)  ! (npt, n)
    real(dp) :: fval(:)
    real(dp) :: xopt(:)
    real(dp) :: gopt(:)
    real(dp) :: hq(:)
    real(dp) :: pq(:)
    real(dp) :: bmat(:,:)    ! (ndim,n)
    real(dp) :: zmat(:,:)     ! (npt,npt--np)
    integer, intent(in) :: ndim
    real(dp) :: sl(:)
    real(dp) :: su(:)
    real(dp) :: xnew(:)
    real(dp) :: xalt(:)
    real(dp) :: d(:)
    real(dp) :: vlag(:)
    real(dp), target :: w(:)

    !dimension x(:),xl(:),xu(:),xbase(*),xpt(npt,*),fval(*),xopt(*),gopt(*),&
    !    hq(*),pq(*),bmat(ndim,*),zmat(npt,*),sl(*),su(*),xnew(*),xalt(*),d(*),vlag(*),w(*)

    !     The arguments N, NPT, X, XL, XU, RHOBEG, RHOEND, IPRINT, MAXFUN
    !       EFLAG and NF
    !       are identical to the corresponding arguments in SUBROUTINE BOBYQA.
    !     F is the best function value
    !     XBASE holds a shift of origin that should reduce the contributions
    !       from rounding errors to values of the model and Lagrange functions.
    !     XPT is a two-dimensional array that holds the coordinates of the
    !       interpolation points relative to XBASE.
    !     FVAL holds the values of F at the interpolation points.
    !     XOPT is set to the displacement from XBASE of the trust region centre.
    !     GOPT holds the gradient of the quadrati! model at XBASE+XOPT.
    !     HQ holds the explicit second derivatives of the quadrati! model.
    !     PQ contains the parameters of the implicit second derivatives of the
    !       quadrati! model.
    !     BMAT holds the last N columns of H.
    !     ZMAT holds the factorization of the leading NPT by NPT submatrix of H,
    !       this factorization being ZMAT times ZMAT^T, which provides both the
    !       correct rank and positive semi-definiteness.
    !     NDIM is the first dimension of BMAT and has the value NPT+N.
    !     SL and SU hold the differences XL-XBASE and XU-XBASE, respectively.
    !       All the components of every XOPT are going to satisfy the bounds
    !       SL(I) .LEQ. XOPT(I) .LEQ. SU(I), with appropriate equalities when
    !       XOPT is on a constraint boundary.
    !     XNEW is chosen by SUBROUTINE TRSBOX or ALTMOV. Usually XBASE+XNEW is the
    !       vector of variables for the next function call. XNEW also satisfies
    !       the SL and SU constraints in the way that has just been mentioned.
    !     XALT is an alternative to XNEW, chosen by ALTMOV, that may replace XNEW
    !       in order to increase the denominator in the updating of UPDATE.
    !     D is reserved for a trial step from XOPT, which is usually XNEW-XOPT.
    !     VLAG contains the values of the Lagrange functions at a new point X.
    !       They are part of a product that requires VLAG to be of length NDIM.
    !     W is a one-dimensional array that is used for working space. Its length
    !       must be at least 3*NDIM = 3*(NPT+N).

    real(dp) :: half,one,ten,tenth,two,zero,xoptsq,fsave,rho,delta,diffa,diffb
    real(dp) :: temp,dsq,crvmin,dnorm,distsq,errbig,diffc,frhosq,bdtol,bdtest
    real(dp) :: curv,fracsq,sumpq,sval,sumz,sumw,adelt,alpha,cauchy,suma,sumb
    real(dp) :: beta,bsum,dx,denom,delsq,scaden,biglsq,hdiag,den,fopt,vquad
    real(dp) :: diff,ratio,densav,pqold,gqsq,gisq,dist
    integer :: np,nptm,nh,kopt,i,kbase,nresc,ntrits,itest,nfsav,ih,j,k
    integer :: ip,jj,knew,jp,ksav
    integer :: nwork
    real(dp), dimension(:,:), pointer :: ptsaux

    !     Set some constants.

    half=0.5d0
    one=1.0d0
    ten=10.0d0
    tenth=0.1d0
    two=2.0d0
    zero=0.0d0
    np=n+1
    nptm=npt-np
    nh=(n*np)/2
    nwork = size(w)

    ! initialization
    restart_flag = .false.

    !     The call of PRELIM sets the elements of XBASE, XPT, FVAL, GOPT, HQ, PQ,
    !     BMAT and ZMAT for the first iteration, with the corresponding values of
    !     of NF and KOPT, which are the number of function calls so far and the
    !     index of the interpolation point at the trust region centre. Then the
    !     initial XOPT is set too. The branch to label 720 occurs if MAXFUN is
    !     less than NPT. GOPT will be updated if KOPT is different from KBASE.

    call prelim(func,n,npt,x,xl,xu,rhobeg,iprint,maxfun,xbase,xpt,fval,gopt,hq,pq,bmat,zmat,ndim,sl,su,nf,kopt)
    xoptsq=zero
    do i=1,n
        xopt(i)=xpt(kopt,i)
        xoptsq=xoptsq+xopt(i)**2
    end do
    fsave=fval(1)
    if (nf .lt. npt) then
        eflag = 0 ! max iterations reached
        if (iprint .gt. 0) print 390
        goto 720
    end if
    kbase=1

    !     Complete the settings that are required for the iterative procedure.

    rho=rhobeg
    delta=rho
    nresc=nf
    ntrits=0
    diffa=zero
    diffb=zero
    itest=0
    nfsav=nf

    !     Update GOPT if necessary before the first iteration and after each
    !     call of RESCUE that makes a call of the function.

20  if (kopt .ne. kbase) then
        ih=0
        do j=1,n
            do i=1,j
                ih=ih+1
                if (i .lt. j) gopt(j)=gopt(j)+hq(ih)*xopt(i)
                gopt(i)=gopt(i)+hq(ih)*xopt(j)
            end do
        end do
        if (nf .gt. npt) then
            do k=1,npt
                temp=zero
                do j=1,n
                    temp=temp+xpt(k,j)*xopt(j)
                end do
                temp=pq(k)*temp
                do i=1,n
                    gopt(i)=gopt(i)+temp*xpt(k,i)
                end do
            end do
        end if
    end if

    !     Generate the next point in the trust region that provides a small value
    !     of the quadratic model subject to the constraints on the variables.
    !     The integer NTRITS is set to the number "trust region" iterations that
    !     have occurred since the last "alternative" iteration. If the length
    !     of XNEW-XOPT is less than HALF*RHO, however, then there is a branch to
    !     label 650 or 680 with NTRITS=-1, instead of calculating F at XNEW.

60  continue

!60  call trsbox (n,npt,xpt,xopt,gopt,hq,pq,sl,su,delta,xnew,d,w,w(np),w(np+n),w(np+2*n),w(np+3*n),dsq,crvmin)
    call trsbox (n,npt,xpt,xopt,gopt,hq,pq,sl,su,delta,xnew,d,&
        w(1:n),w(np:2*n),w(np+n:3*n),w(np+2*n:4*n),w(np+3*n:nwork),dsq,crvmin)
    !   w,     w(np),    w(np+n),    w(np+2*n),    w(np+3*n)
    dnorm=dmin1(delta,dsqrt(dsq))
    if (dnorm .lt. half*rho) then
        ntrits=-1
        distsq=(ten*rho)**2
        if (nf .le. nfsav+2) goto 650

        !     The following choice between labels 650 and 680 depends on whether or
        !     not our work with the current RHO seems to be complete. Either RHO is
        !     decreased or termination occurs if the errors in the quadratic model at
        !     the last three interpolation points compare favourably with predictions
        !     of likely improvements to the model within distance HALF*RHO of XOPT.

        errbig=dmax1(diffa,diffb,diffc)
        frhosq=0.125d0*rho*rho
        if (crvmin .gt. zero .and. errbig .gt. frhosq*crvmin) goto 650
        bdtol=errbig/rho
        do 80 j=1,n
            bdtest=bdtol
            if (xnew(j) .eq. sl(j)) bdtest=w(j)
            if (xnew(j) .eq. su(j)) bdtest=-w(j)
            if (bdtest .lt. bdtol) then
                curv=hq((j+j*j)/2)
                do k=1,npt
                    curv=curv+pq(k)*xpt(k,j)**2
                end do
                bdtest=bdtest+half*curv*rho
                if (bdtest .lt. bdtol) goto 650
            end if
80      continue
        goto 680
    end if
    ntrits=ntrits+1

    !     Severe cancellation is likely to occur if XOPT is too far from XBASE.
    !     If the following test holds, then XBASE is shifted so that XOPT becomes
    !     zero. The appropriate changes are made to BMAT and to the second
    !     derivatives of the current model, beginning with the changes to BMAT
    !     that do not depend on ZMAT. VLAG is used temporarily for working space.

90  if (dsq .le. 1.0d-3*xoptsq) then
        fracsq=0.25d0*xoptsq
        sumpq=zero
        do k=1,npt
            sumpq=sumpq+pq(k)
            sval=-half*xoptsq
            do i=1,n
                sval=sval+xpt(k,i)*xopt(i)
            end do
            w(npt+k)=sval
            temp=fracsq-half*sval
            do i=1,n
                w(i)=bmat(k,i)
                vlag(i)=sval*xpt(k,i)+temp*xopt(i)
                ip=npt+i
                do j=1,i
                    bmat(ip,j)=bmat(ip,j)+w(i)*vlag(j)+vlag(i)*w(j)
                end do
            end do
        end do

        !     Then the revisions of BMAT that depend on ZMAT are calculated.

        do jj=1,nptm
            sumz=zero
            sumw=zero
            do k=1,npt
                sumz=sumz+zmat(k,jj)
                vlag(k)=w(npt+k)*zmat(k,jj)
                sumw=sumw+vlag(k)
            end do
            do j=1,n
                sval=(fracsq*sumz-half*sumw)*xopt(j)
                do k=1,npt
                    sval=sval+vlag(k)*xpt(k,j)
                end do
                w(j)=sval
                do k=1,npt
                    bmat(k,j)=bmat(k,j)+sval*zmat(k,jj)
                end do
            end do
            do i=1,n
                ip=i+npt
                temp=w(i)
                do j=1,i
                    bmat(ip,j)=bmat(ip,j)+temp*w(j)
                end do
            end do
        end do

        !     The following instructions complete the shift, including the changes
        !     to the second derivative parameters of the quadratic model.

        ih=0
        do j=1,n
            w(j)=-half*sumpq*xopt(j)
            do k=1,npt
                w(j)=w(j)+pq(k)*xpt(k,j)
                xpt(k,j)=xpt(k,j)-xopt(j)
            end do
            do i=1,j
                ih=ih+1
                hq(ih)=hq(ih)+w(i)*xopt(j)+xopt(i)*w(j)
                bmat(npt+i,j)=bmat(npt+j,i)
            end do
        end do
        do i=1,n
            xbase(i)=xbase(i)+xopt(i)
            xnew(i)=xnew(i)-xopt(i)
            sl(i)=sl(i)-xopt(i)
            su(i)=su(i)-xopt(i)
            xopt(i)=zero
        end do
        xoptsq=zero
    end if
    if (ntrits .eq. 0) goto 210
    goto 230

    !     XBASE is also moved to XOPT by a call of RESCUE. This calculation is
    !     more expensive than the previous shift, because new matrices BMAT and
    !     ZMAT are generated from scratch, which may include the replacement of
    !     interpolation points whose positions seem to be causing near linear
    !     dependence in the interpolation conditions. Therefore RESCUE is called
    !     only if rounding errors have reduced by at least a factor of two the
    !     denominator of the formula for updating the H matrix. It provides a
    !     useful safeguard, but is not invoked in most applications of BOBYQA.

190 nfsav=nf
    kbase=kopt
    ptsaux(1:2,1:n) => w(1:2*n) ! reshape to pass as 2d array to rescue
    call rescue(func,n,npt,xl,xu,iprint,maxfun,xbase,xpt,fval,&
        xopt,gopt,hq,pq,bmat,zmat,ndim,sl,su,nf,delta,kopt,&
        vlag,ptsaux,w(n+np:ndim+np-1),w(ndim+np:nwork))
    !        w,       w(n+np),          w(ndim+np))

    !     XOPT is updated now in case the branch below to label 720 is taken.
    !     Any updating of GOPT occurs after the branch below to label 20, which
    !     leads to a trust region iteration as does the branch to label 60.

    xoptsq=zero
    if (kopt .ne. kbase) then
        do i=1,n
            xopt(i)=xpt(kopt,i)
            xoptsq=xoptsq+xopt(i)**2
        end do
    end if
    if (nf .lt. 0) then
        nf=maxfun
        eflag = 0 ! max iterations reached
        if (iprint .gt. 0) print 390
        goto 720
    end if
    nresc=nf
    if (nfsav .lt. nf) then
        nfsav=nf
        goto 20
    end if
    if (ntrits .gt. 0) goto 60

    !     Pick two alternative vectors of variables, relative to XBASE, that
    !     are suitable as new positions of the KNEW-th interpolation point.
    !     Firstly, XNEW is set to the point on a line through XOPT and another
    !     interpolation point that minimizes the predicted value of the next
    !     denominator, subject to ||XNEW - XOPT|| .LEQ. ADELT and to the SL
    !     and SU bounds. Secondly, XALT is set to the best feasible point on
    !     a constrained version of the Cauchy step of the KNEW-th Lagrange
    !     function, the corresponding value of the square of this function
    !     being returned in CAUCHY. The choice between these alternatives is
    !     going to be made when the denominator is calculated.

210 continue

!210 call altmov (n,npt,xpt,xopt,bmat,zmat,ndim,sl,su,kopt,knew,adelt,xnew,xalt,alpha,cauchy,w,w(np),w(ndim+1))
    call altmov (n,npt,xpt,xopt,bmat,zmat,ndim,sl,su,kopt,knew,adelt,xnew,xalt,alpha,cauchy,&
        w(1:n),w(np:ndim),w(ndim+1:nwork))
    !   w,     w(np),     w(ndim+1)
    do i=1,n
        d(i)=xnew(i)-xopt(i)
    end do

    !     Calculate VLAG and BETA for the current choice of D. The scalar
    !     product of D with XPT(K,.) is going to be held in W(NPT+K) for
    !     use when VQUAD is calculated.

230 do k=1,npt
        suma=zero
        sumb=zero
        sval=zero
        do j=1,n
            suma=suma+xpt(k,j)*d(j)
            sumb=sumb+xpt(k,j)*xopt(j)
            sval=sval+bmat(k,j)*d(j)
        end do
        w(k)=suma*(half*suma+sumb)
        vlag(k)=sval
        w(npt+k)=suma
    end do
    beta=zero
    do jj=1,nptm
        sval=zero
        do k=1,npt
            sval=sval+zmat(k,jj)*w(k)
        end do
        beta=beta-sval*sval
        do k=1,npt
            vlag(k)=vlag(k)+sval*zmat(k,jj)
        end do
    end do
    dsq=zero
    bsum=zero
    dx=zero
    do j=1,n
        dsq=dsq+d(j)**2
        sval=zero
        do k=1,npt
            sval=sval+w(k)*bmat(k,j)
        end do
        bsum=bsum+sval*d(j)
        jp=npt+j
        do i=1,n
            sval=sval+bmat(jp,i)*d(i)
        end do
        vlag(jp)=sval
        bsum=bsum+sval*d(j)
        dx=dx+d(j)*xopt(j)
    end do
    beta=dx*dx+dsq*(xoptsq+dx+dx+half*dsq)+beta-bsum
    vlag(kopt)=vlag(kopt)+one

    !     If NTRITS is zero, the denominator may be increased by replacing
    !     the step D of ALTMOV by a Cauchy step. Then RESCUE may be called if
    !     rounding errors have damaged the chosen denominator.

    if (ntrits .eq. 0) then
        denom=vlag(knew)**2+alpha*beta
        if (denom .lt. cauchy .and. cauchy .gt. zero) then
            do i=1,n
                xnew(i)=xalt(i)
                d(i)=xnew(i)-xopt(i)
            end do
            cauchy=zero
            go to 230
        end if
        if (denom .le. half*vlag(knew)**2) then
            if (nf .gt. nresc) goto 190
            eflag = 2 ! too much cancellation in a denominator
            if (iprint .gt. 0) print 320
320         format (/5x,'return from BOBYQA because of much',' cancellation in a denominator.')
            goto 720
        end if

        !     Alternatively, if NTRITS is positive, then set KNEW to the index of
        !     the next interpolation point to be deleted to make room for a trust
        !     region step. Again RESCUE may be called if rounding errors have damaged
        !     the chosen denominator, which is the reason for attempting to select
        !     KNEW before calculating the next value of the objective function.

    else
        delsq=delta*delta
        scaden=zero
        biglsq=zero
        knew=0
        do 350 k=1,npt
            if (k .eq. kopt) goto 350
            hdiag=zero
            do jj=1,nptm
                hdiag=hdiag+zmat(k,jj)**2
            end do
            den=beta*hdiag+vlag(k)**2
            distsq=zero
            do j=1,n
                distsq=distsq+(xpt(k,j)-xopt(j))**2
            end do
            temp=dmax1(one,(distsq/delsq)**2)
            if (temp*den .gt. scaden) then
                scaden=temp*den
                knew=k
                denom=den
            end if
            biglsq=dmax1(biglsq,temp*vlag(k)**2)
350     continue
        if (scaden .le. half*biglsq) then
            if (nf .gt. nresc) goto 190
            eflag = 2 ! too much cancellation in a denominator
            if (iprint .gt. 0) print 320
            goto 720
        end if
    end if

    !     Put the variables for the next calculation of the objective function
    !       in XNEW, with any adjustments for the bounds.


    !     Calculate the value of the objective function at XBASE+XNEW, unless
    !       the limit on the number of calculations of F has been reached.

360 do 380 i=1,n
        x(i)=dmin1(dmax1(xl(i),xbase(i)+xnew(i)),xu(i))
        if (xnew(i) .eq. sl(i)) x(i)=xl(i)
        if (xnew(i) .eq. su(i)) x(i)=xu(i)
380 continue
    if (nf .ge. maxfun) then
        eflag = 0 ! maximum iterations
        if (iprint .gt. 0) print 390
390     format (/4X,'Return from BOBYQA because function has been',' called MAXFUN times.')
        goto 720
    end if
    nf=nf+1
    !call calfun (n,x,f)
    f = func%evaluate(x)
    if (iprint .eq. 3) then
        print 400, nf,f,(x(i),i=1,n)
400     format (/4X,'Function number',I6,'    F =',1PD18.10,'    The corresponding X is:'/(2X,5D15.6))
    end if
    if (ntrits .eq. -1) then
        fsave=f
        goto 720
    end if

    !     Use the quadratic model to predict the change in F due to the step D,
    !       and set DIFF to the error of this prediction.

    fopt=fval(kopt)
    vquad=zero
    ih=0
    do j=1,n
        vquad=vquad+d(j)*gopt(j)
        do i=1,j
            ih=ih+1
            temp=d(i)*d(j)
            if (i .eq. j) temp=half*temp
            vquad=vquad+hq(ih)*temp
        end do
    end do
    do k=1,npt
        vquad=vquad+half*pq(k)*w(npt+k)**2
    end do
    diff=f-fopt-vquad
    diffc=diffb
    diffb=diffa
    diffa=dabs(diff)
    if (dnorm .gt. rho) nfsav=nf

    !     Pick the next value of DELTA after a trust region step.

    if (ntrits .gt. 0) then
        if (vquad .ge. zero) then
            eflag = 3 ! trust region step has failed to reduce Q
            if (iprint .gt. 0) print 430
430         format (/4X,'Return from BOBYQA because a trust',' region step has failed to reduce Q.')
            goto 720
        end if
        ratio=(f-fopt)/vquad
        if (ratio .le. tenth) then
            ! default value, gamma_dec = 0.5
            ! Py-BOBYQA sets this to 0.98 for noisy problems
            delta=dmin1(gamma_dec*delta,dnorm)
        else if (ratio .le. 0.7d0) then
            ! default value, gamma_dec = 0.5
            ! Py-BOBYQA sets this to 0.98 for noisy problems
            delta=dmax1(gamma_dec*delta,dnorm)
        else
            delta=dmax1(half*delta,dnorm+dnorm)
        end if
        if (delta .le. 1.5d0*rho) delta=rho

        !     Recalculate KNEW and DENOM if the new F is less than FOPT.

        if (f .lt. fopt) then
            ksav=knew
            densav=denom
            delsq=delta*delta
            scaden=zero
            biglsq=zero
            knew=0
            do k=1,npt
                hdiag=zero
                do jj=1,nptm
                    hdiag=hdiag+zmat(k,jj)**2
                end do
                den=beta*hdiag+vlag(k)**2
                distsq=zero
                do j=1,n
                    distsq=distsq+(xpt(k,j)-xnew(j))**2
                end do
                temp=dmax1(one,(distsq/delsq)**2)
                if (temp*den .gt. scaden) then
                    scaden=temp*den
                    knew=k
                    denom=den
                end if
                biglsq=dmax1(biglsq,temp*vlag(k)**2)
            end do
            if (scaden .le. half*biglsq) then
                knew=ksav
                denom=densav
            end if
        end if
    end if

    !     Update BMAT and ZMAT, so that the KNEW-th interpolation point can be
    !     moved. Also update the second derivative terms of the model.

    call update (n,npt,bmat,zmat,ndim,vlag,beta,denom,knew,w)
    ih=0
    pqold=pq(knew)
    pq(knew)=zero
    do i=1,n
        temp=pqold*xpt(knew,i)
        do j=1,i
            ih=ih+1
            hq(ih)=hq(ih)+temp*xpt(knew,j)
        end do
    end do
    do jj=1,nptm
        temp=diff*zmat(knew,jj)
        do k=1,npt
            pq(k)=pq(k)+temp*zmat(k,jj)
        end do
    end do

    !     Include the new interpolation point, and make the changes to GOPT at
    !     the old XOPT that are caused by the updating of the quadratic model.

    fval(knew)=f
    do i=1,n
        xpt(knew,i)=xnew(i)
        w(i)=bmat(knew,i)
    end do
    do k=1,npt
        suma=zero
        do jj=1,nptm
            suma=suma+zmat(knew,jj)*zmat(k,jj)
        end do
        sumb=zero
        do j=1,n
            sumb=sumb+xpt(k,j)*xopt(j)
        end do
        temp=suma*sumb
        do i=1,n
            w(i)=w(i)+temp*xpt(k,i)
        end do
    end do
    do i=1,n
        gopt(i)=gopt(i)+diff*w(i)
    end do

    !     Update XOPT, GOPT and KOPT if the new calculated F is less than FOPT.

    if (f .lt. fopt) then
        kopt=knew
        xoptsq=zero
        ih=0
        do j=1,n
            xopt(j)=xnew(j)
            xoptsq=xoptsq+xopt(j)**2
            do i=1,j
                ih=ih+1
                if (i .lt. j) gopt(j)=gopt(j)+hq(ih)*d(i)
                gopt(i)=gopt(i)+hq(ih)*d(j)
            end do
        end do
        do k=1,npt
            temp=zero
            do j=1,n
                temp=temp+xpt(k,j)*d(j)
            end do
            temp=pq(k)*temp
            do i=1,n
                gopt(i)=gopt(i)+temp*xpt(k,i)
            end do
        end do
    end if

    !     Calculate the parameters of the least Frobenius norm interpolant to
    !     the current data, the gradient of this interpolant at XOPT being put
    !     into VLAG(NPT+I), I=1,2,...,N.

    if (ntrits .gt. 0) then
        do k=1,npt
            vlag(k)=fval(k)-fval(kopt)
            w(k)=zero
        end do
        do j=1,nptm
            sval=zero
            do k=1,npt
                sval=sval+zmat(k,j)*vlag(k)
            end do
            do k=1,npt
                w(k)=w(k)+sval*zmat(k,j)
            end do
        end do
        do k=1,npt
            sval=zero
            do j=1,n
                sval=sval+xpt(k,j)*xopt(j)
            end do
            w(k+npt)=w(k)
            w(k)=sval*w(k)
        end do
        gqsq=zero
        gisq=zero
        do i=1,n
            sval=zero
            do k=1,npt
                sval=sval+bmat(k,i)*vlag(k)+xpt(k,i)*w(k)
            end do
            if (xopt(i) .eq. sl(i)) then
                gqsq=gqsq+dmin1(zero,gopt(i))**2
                gisq=gisq+dmin1(zero,sval)**2
            else if (xopt(i) .eq. su(i)) then
                gqsq=gqsq+dmax1(zero,gopt(i))**2
                gisq=gisq+dmax1(zero,sval)**2
            else
                gqsq=gqsq+gopt(i)**2
                gisq=gisq+sval*sval
            end if
            vlag(npt+i)=sval
        end do

        !     Test whether to replace the new quadratic model by the least Frobenius
        !     norm interpolant, making the replacement if the test is satisfied.

        itest=itest+1
        if (gqsq .lt. ten*gisq) itest=0
        if (itest .ge. 3) then
            do 640 i=1,max0(npt,nh)
                if (i .le. n) gopt(i)=vlag(npt+i)
                if (i .le. npt) pq(i)=w(npt+i)
                if (i .le. nh) hq(i)=zero
                itest=0
640         continue
        end if
    end if

    !     Check whether restart needed do to noise
    if ( allow_restarts ) then
        if ( is_noisy_restart_needed (npt,fval,noise_level) ) then
            ! RESTART needed due to noise
            restart_flag = .true.
            goto 720
        end if
    end if

    !     If a trust region step has provided a sufficient decrease in F, then
    !     branch for another trust region calculation. The case NTRITS=0 occurs
    !     when the new interpolation point was reached by an alternative step.

    if (ntrits .eq. 0) goto 60
    if (f .le. fopt+tenth*vquad) goto 60

    !     Alternatively, find out if the interpolation points are close enough
    !       to the best point so far.

    distsq=dmax1((two*delta)**2,(ten*rho)**2)
650 knew=0
    do 670 k=1,npt
        sval=zero
        do j=1,n
            sval=sval+(xpt(k,j)-xopt(j))**2
        end do
        if (sval .gt. distsq) then
            knew=k
            distsq=sval
        end if
670 continue

    !     If KNEW is positive, then ALTMOV finds alternative new positions for
    !     the KNEW-th interpolation point within distance ADELT of XOPT. It is
    !     reached via label 90. Otherwise, there is a branch to label 60 for
    !     another trust region iteration, unless the calculations with the
    !     current RHO are complete.

    if (knew .gt. 0) then
        dist=dsqrt(distsq)
        if (ntrits .eq. -1) then
            delta=dmin1(tenth*delta,half*dist)
            if (delta .le. 1.5d0*rho) delta=rho
        end if
        ntrits=0
        adelt=dmax1(dmin1(tenth*dist,delta),rho)
        dsq=adelt*adelt
        goto 90
    end if
    if (ntrits .eq. -1) goto 680
    if (ratio .gt. zero) goto 60
    if (dmax1(delta,dnorm) .gt. rho) goto 60

    !     The calculations with the current value of RHO are complete. Pick the
    !       next values of RHO and DELTA.

680 if (rho .gt. rhoend) then
        ! default value of deltafac = 0.5 (called alpha2 in Py-BOBYQA)
        ! Py-BOBYQA sets to 0.95 for noisy problems
        delta=deltafac*rho
        ratio=rho/rhoend
        if (ratio .le. 16.0d0) then
            rho=rhoend
        else if (ratio .le. 250.0d0) then
            rho=dsqrt(ratio)*rhoend
        else
            !rho=tenth*rho
            ! changed by Patrick Macnamara
            ! default value is rhofac = 0.1, but this provides the option
            ! of slowing down convergence.
            ! Parameter is called alpha1 in Py-BOBQYA, sets to 0.95 for noisy problems
            rho=rhofac*rho
        end if
        delta=dmax1(delta,rho)
        if (iprint .ge. 2) then
            if (iprint .ge. 3) print 690
690         format (5X)
            print 700, RHO,NF
700         format (/4X,'New RHO =',1PD11.4,5X,'Number of',' function values =',I6)
            print 710, FVAL(KOPT),(XBASE(I)+XOPT(I),I=1,N)
710         format (4X,'Least value of F =',1PD23.15,9X,'The corresponding X is:'/(2X,5D15.6))
        end if
        ntrits=0
        nfsav=nf
        goto 60
    end if

    !     Return from the calculation, after another Newton-Raphson step, if
    !       it is too short to have been tried before.

    if (ntrits .eq. -1) goto 360
720 if (fval(kopt) .le. fsave) then
        do 730 i=1,n
            x(i)=dmin1(dmax1(xl(i),xbase(i)+xopt(i)),xu(i))
            if (xopt(i) .eq. sl(i)) x(i)=xl(i)
            if (xopt(i) .eq. su(i)) x(i)=xu(i)
730     continue
        f=fval(kopt)
    end if
    if (iprint .ge. 1) then
        if (restart_flag) then
            print '(/4X,"BOBYQA Restart Triggered Since All Function Values within Noise Level")'
        end if
        print 740, nf
740     format (/4X,'At the return from BOBYQA',5X,'Number of function values =',I6)
        print 710, f,(x(i),i=1,n)
    end if
    return
    end subroutine bobyqb

    !**************************************************************************
    ! function is_noisy_restart_needed
    !**************************************************************************
    function is_noisy_restart_needed (npt,fval,noise_level) result(restart)
    integer, intent(in) :: npt
    real(dp), intent(in) :: fval(:)
    real(dp), intent(in) :: noise_level

    real(dp) :: fmin, fmax, fval_i
    integer :: i
    logical :: restart

    fmin = fval(1)
    fmax = fval(1)

    do i = 2,npt
        fval_i = fval(i)
        if (fval_i > fmax) then
            fmax = fval_i
        end if
        if (fval_i < fmin) then
            fmin = fval_i
        end if
    end do

    ! trigger restart if all function values are within the noise level
    restart = 0.5_dp*(fmax-fmin) <= noise_level

    end function is_noisy_restart_needed

    !**************************************************************************
    ! subroutine altmov
    !**************************************************************************
    subroutine altmov (n,npt,xpt,xopt,bmat,zmat,ndim,sl,su,kopt,knew,adelt,xnew,xalt,alpha,cauchy,glag,hcol,w)

    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp) :: xpt
    real(dp) :: xopt
    real(dp) :: bmat
    real(dp) :: zmat
    integer, intent(in) :: ndim
    real(dp) :: sl
    real(dp) :: su
    integer, intent(in) :: kopt
    integer :: knew
    real(dp) :: adelt
    real(dp) :: xnew
    real(dp) :: xalt
    real(dp) :: alpha
    real(dp) :: cauchy
    real(dp) :: glag
    real(dp) :: hcol
    real(dp) :: w

    dimension xpt(:,:),xopt(:),bmat(:,:),zmat(:,:),sl(:),su(:),xnew(:),xalt(:),glag(:),hcol(:),w(:)

    !     The arguments N, NPT, XPT, XOPT, BMAT, ZMAT, NDIM, SL and SU all have
    !       the same meanings as the corresponding arguments of BOBYQB.
    !     KOPT is the index of the optimal interpolation point.
    !     KNEW is the index of the interpolation point that is going to be moved.
    !     ADELT is the current trust region bound.
    !     XNEW will be set to a suitable new position for the interpolation point
    !       XPT(KNEW,.). Specifically, it satisfies the SL, SU and trust region
    !       bounds and it should provide a large denominator in the next call of
    !       UPDATE. The step XNEW-XOPT from XOPT is restricted to moves along the
    !       straight lines through XOPT and another interpolation point.
    !     XALT also provides a large value of the modulus of the KNEW-th Lagrange
    !       function subject to the constraints that have been mentioned, its main
    !       difference from XNEW being that XALT-XOPT is a constrained version of
    !       the Cauchy step within the trust region. An exception is that XALT is
    !       not calculated if all components of GLAG (see below) are zero.
    !     ALPHA will be set to the KNEW-th diagonal element of the H matrix.
    !     CAUCHY will be set to the square of the KNEW-th Lagrange function at
    !       the step XALT-XOPT from XOPT for the vector XALT that is returned,
    !       except that CAUCHY is set to zero if XALT is not calculated.
    !     GLAG is a working space vector of length N for the gradient of the
    !       KNEW-th Lagrange function at XOPT.
    !     HCOL is a working space vector of length NPT for the second derivative
    !       coefficients of the KNEW-th Lagrange function.
    !     W is a working space vector of length 2N that is going to hold the
    !       constrained Cauchy step from XOPT of the Lagrange function, followed
    !       by the downhill version of XALT when the uphill step is calculated.

    !     Set the first NPT components of W to the leading elements of the
    !     KNEW-th column of the H matrix.

    real(dp) :: half,one,zero,const,temp,ha,presav,dderiv,distsq,subd,slbd,sumin,diff
    real(dp) :: step,vlag,tempd,tempa,tempb,predsq,stpsav,bigstp,wfixsq,ggfree
    real(dp) :: wsqsav,gw,curv,scale,csave
    integer :: i,k,j,ilbd,iubd,isbd,ksav,ibdsav,iflag

    half=0.5d0
    one=1.0d0
    zero=0.0d0
    const=one+dsqrt(2.0d0)
    do k=1,npt
        hcol(k)=zero
    end do
    do j=1,npt-n-1
        temp=zmat(knew,j)
        do k=1,npt
            hcol(k)=hcol(k)+temp*zmat(k,j)
        end do
    end do
    alpha=hcol(knew)
    ha=half*alpha

    !     Calculate the gradient of the KNEW-th Lagrange function at XOPT.

    do i=1,n
        glag(i)=bmat(knew,i)
    end do
    do k=1,npt
        temp=zero
        do j=1,n
            temp=temp+xpt(k,j)*xopt(j)
        end do
        temp=hcol(k)*temp
        do i=1,n
            glag(i)=glag(i)+temp*xpt(k,i)
        end do
    end do

    !     Search for a large denominator along the straight lines through XOPT
    !     and another interpolation point. SLBD and SUBD will be lower and upper
    !     bounds on the step along each of these lines in turn. PREDSQ will be
    !     set to the square of the predicted denominator for each line. PRESAV
    !     will be set to the largest admissible value of PREDSQ that occurs.

    presav=zero
    do 80 k=1,npt
        if (k .eq. kopt) goto 80
        dderiv=zero
        distsq=zero
        do i=1,n
            temp=xpt(k,i)-xopt(i)
            dderiv=dderiv+glag(i)*temp
            distsq=distsq+temp*temp
        end do
        subd=adelt/dsqrt(distsq)
        slbd=-subd
        ilbd=0
        iubd=0
        sumin=dmin1(one,subd)

        !     Revise SLBD and SUBD if necessary because of the bounds in SL and SU.

        do 70 i=1,n
            temp=xpt(k,i)-xopt(i)
            if (temp .gt. zero) then
                if (slbd*temp .lt. sl(i)-xopt(i)) then
                    slbd=(sl(i)-xopt(i))/temp
                    ilbd=-i
                end if
                if (subd*temp .gt. su(i)-xopt(i)) then
                    subd=dmax1(sumin,(su(i)-xopt(i))/temp)
                    iubd=i
                end if
            else if (temp .lt. zero) then
                if (slbd*temp .gt. su(i)-xopt(i)) then
                    slbd=(su(i)-xopt(i))/temp
                    ilbd=i
                end if
                if (subd*temp .lt. sl(i)-xopt(i)) then
                    subd=dmax1(sumin,(sl(i)-xopt(i))/temp)
                    iubd=-i
                end if
            end if
70      continue

        !     Seek a large modulus of the KNEW-th Lagrange function when the index
        !     of the other interpolation point on the line through XOPT is KNEW.

        if (k .eq. knew) then
            diff=dderiv-one
            step=slbd
            vlag=slbd*(dderiv-slbd*diff)
            isbd=ilbd
            temp=subd*(dderiv-subd*diff)
            if (dabs(temp) .gt. dabs(vlag)) then
                step=subd
                vlag=temp
                isbd=iubd
            end if
            tempd=half*dderiv
            tempa=tempd-diff*slbd
            tempb=tempd-diff*subd
            if (tempa*tempb .lt. zero) then
                temp=tempd*tempd/diff
                if (dabs(temp) .gt. dabs(vlag)) then
                    step=tempd/diff
                    vlag=temp
                    isbd=0
                end if
            end if

            !     Search along each of the other lines through XOPT and another point.

        else
            step=slbd
            vlag=slbd*(one-slbd)
            isbd=ilbd
            temp=subd*(one-subd)
            if (dabs(temp) .gt. dabs(vlag)) then
                step=subd
                vlag=temp
                isbd=iubd
            end if
            if (subd .gt. half) then
                if (dabs(vlag) .lt. 0.25d0) then
                    step=half
                    vlag=0.25d0
                    isbd=0
                end if
            end if
            vlag=vlag*dderiv
        end if

        !     Calculate PREDSQ for the current line search and maintain PRESAV.

        temp=step*(one-step)*distsq
        predsq=vlag*vlag*(vlag*vlag+ha*temp*temp)
        if (predsq .gt. presav) then
            presav=predsq
            ksav=k
            stpsav=step
            ibdsav=isbd
        end if
80  continue

    !     Construct XNEW in a way that satisfies the bound constraints exactly.

    do i=1,n
        temp=xopt(i)+stpsav*(xpt(ksav,i)-xopt(i))
        xnew(i)=dmax1(sl(i),dmin1(su(i),temp))
    end do
    if (ibdsav .lt. 0) xnew(-ibdsav)=sl(-ibdsav)
    if (ibdsav .gt. 0) xnew(ibdsav)=su(ibdsav)

    !     Prepare for the iterative method that assembles the constrained Cauchy
    !     step in W. The sum of squares of the fixed components of W is formed in
    !     WFIXSQ, and the free components of W are set to BIGSTP.

    bigstp=adelt+adelt
    iflag=0
100 wfixsq=zero
    ggfree=zero
    do 110 i=1,n
        w(i)=zero
        tempa=dmin1(xopt(i)-sl(i),glag(i))
        tempb=dmax1(xopt(i)-su(i),glag(i))
        if (tempa .gt. zero .or. tempb .lt. zero) then
            w(i)=bigstp
            ggfree=ggfree+glag(i)**2
        end if
110 continue
    if (ggfree .eq. zero) then
        cauchy=zero
        goto 200
    end if

    !     Investigate whether more components of W can be fixed.

120 temp=adelt*adelt-wfixsq
    if (temp .gt. zero) then
        wsqsav=wfixsq
        step=dsqrt(temp/ggfree)
        ggfree=zero
        do 130 i=1,n
            if (w(i) .eq. bigstp) then
                temp=xopt(i)-step*glag(i)
                if (temp .le. sl(i)) then
                    w(i)=sl(i)-xopt(i)
                    wfixsq=wfixsq+w(i)**2
                else if (temp .ge. su(i)) then
                    w(i)=su(i)-xopt(i)
                    wfixsq=wfixsq+w(i)**2
                else
                    ggfree=ggfree+glag(i)**2
                end if
            end if
130     continue
        if (wfixsq .gt. wsqsav .and. ggfree .gt. zero) goto 120
    end if

    !     Set the remaining free components of W and all components of XALT,
    !     except that W may be scaled later.

    gw=zero
    do i=1,n
        if (w(i) .eq. bigstp) then
            w(i)=-step*glag(i)
            xalt(i)=dmax1(sl(i),dmin1(su(i),xopt(i)+w(i)))
        else if (w(i) .eq. zero) then
            xalt(i)=xopt(i)
        else if (glag(i) .gt. zero) then
            xalt(i)=sl(i)
        else
            xalt(i)=su(i)
        end if
        gw=gw+glag(i)*w(i)
    end do

    !     Set CURV to the curvature of the KNEW-th Lagrange function along W.
    !     Scale W by a factor less than one if that can reduce the modulus of
    !     the Lagrange function at XOPT+W. Set CAUCHY to the final value of
    !     the square of this function.

    curv=zero
    do k=1,npt
        temp=zero
        do j=1,n
            temp=temp+xpt(k,j)*w(j)
        end do
        curv=curv+hcol(k)*temp*temp
    end do
    if (iflag .eq. 1) curv=-curv
    if (curv .gt. -gw .and. curv .lt. -const*gw) then
        scale=-gw/curv
        do i=1,n
            temp=xopt(i)+scale*w(i)
            xalt(i)=dmax1(sl(i),dmin1(su(i),temp))
        end do
        cauchy=(half*gw*scale)**2
    else
        cauchy=(gw+half*curv)**2
    end if

    !     If IFLAG is zero, then XALT is calculated as before after reversing
    !     the sign of GLAG. Thus two XALT vectors become available. The one that
    !     is chosen is the one that gives the larger value of CAUCHY.

    if (iflag .eq. 0) then
        do i=1,n
            glag(i)=-glag(i)
            w(n+i)=xalt(i)
        end do
        csave=cauchy
        iflag=1
        goto 100
    end if
    if (csave .gt. cauchy) then
        do i=1,n
            xalt(i)=w(n+i)
        end do
        cauchy=csave
    end if
200 return
    end subroutine altmov

    !**************************************************************************
    ! subroutine prelim
    !**************************************************************************
    subroutine prelim (func,n,npt,x,xl,xu,rhobeg,iprint,maxfun,xbase,xpt,fval,gopt,hq,pq,bmat,zmat,ndim,sl,su,nf,kopt)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(inout) :: x
    real(dp), intent(in) :: xl
    real(dp), intent(in) :: xu
    real(dp), intent(in) :: rhobeg
    integer, intent(in) :: iprint
    integer, intent(in) :: maxfun
    real(dp) :: xbase
    real(dp) :: xpt
    real(dp) :: fval
    real(dp) :: gopt
    real(dp) :: hq
    real(dp) :: pq
    real(dp) :: bmat
    real(dp) :: zmat
    integer, intent(in) :: ndim
    real(dp) :: sl
    real(dp) :: su
    integer :: nf
    integer :: kopt

    dimension x(:),xl(:),xu(:),xbase(:),xpt(:,:),fval(:),gopt(:),hq(:),pq(:),bmat(:,:),zmat(:,:),sl(:),su(:)

    !     The arguments N, NPT, X, XL, XU, RHOBEG, IPRINT and MAXFUN are the
    !       same as the corresponding arguments in SUBROUTINE BOBYQA.
    !     The arguments XBASE, XPT, FVAL, HQ, PQ, BMAT, ZMAT, NDIM, SL and SU
    !       are the same as the corresponding arguments in BOBYQB, the elements
    !       of SL and SU being set in BOBYQA.
    !     GOPT is usually the gradient of the quadratic model at XOPT+XBASE, but
    !       it is set by PRELIM to the gradient of the quadratic model at XBASE.
    !       If XOPT is nonzero, BOBYQB will change it to its usual value later.
    !     NF is maintaned as the number of function calls so far.
    !     KOPT will be such that the least calculated value of F so far is at
    !       the point XPT(KOPT,.)+XBASE in the space of the variables.
    !
    !     SUBROUTINE PRELIM sets the elements of XBASE, XPT, FVAL, GOPT, HQ, PQ,
    !     BMAT and ZMAT for the first iteration, and it maintains the values of
    !     NF and KOPT. The vector X is also changed by PRELIM.

    real(dp) :: half,one,two,zero,rhosq,recip,stepa,stepb,f,fbeg,temp,diff
    integer :: np,j,k,i,ih,nfm,nfx,jpt,ipt,itemp

    !     Set some constants.

    half=0.5d0
    one=1.0d0
    two=2.0d0
    zero=0.0d0
    rhosq=rhobeg*rhobeg
    recip=one/rhosq
    np=n+1

    !     Set XBASE to the initial vector of variables, and set the initial
    !     elements of XPT, BMAT, HQ, PQ and ZMAT to zero.

    do j=1,n
        xbase(j)=x(j)
        do k=1,npt
            xpt(k,j)=zero
        end do
        do i=1,ndim
            bmat(i,j)=zero
        end do
    end do
    do ih=1,(n*np)/2
        hq(ih)=zero
    end do
    do k=1,npt
        pq(k)=zero
        do j=1,npt-np
            zmat(k,j)=zero
        end do
    end do

    !     Begin the initialization procedure. NF becomes one more than the number
    !     of function values so far. The coordinates of the displacement of the
    !     next initial interpolation point from XBASE are set in XPT(NF+1,.).

    nf=0
50  nfm=nf
    nfx=nf-n
    nf=nf+1
    if (nfm .le. 2*n) then
        if (nfm .ge. 1 .and. nfm .le. n) then
            stepa=rhobeg
            if (su(nfm) .eq. zero) stepa=-stepa
            xpt(nf,nfm)=stepa
        else if (nfm .gt. n) then
            stepa=xpt(nf-n,nfx)
            stepb=-rhobeg
            if (sl(nfx) .eq. zero) stepb=dmin1(two*rhobeg,su(nfx))
            if (su(nfx) .eq. zero) stepb=dmax1(-two*rhobeg,sl(nfx))
            xpt(nf,nfx)=stepb
        end if
    else
        itemp=(nfm-np)/n
        jpt=nfm-itemp*n-n
        ipt=jpt+itemp
        if (ipt .gt. n) then
            itemp=jpt
            jpt=ipt-n
            ipt=itemp
        end if
        xpt(nf,ipt)=xpt(ipt+1,ipt)
        xpt(nf,jpt)=xpt(jpt+1,jpt)
    end if

    !     Calculate the next value of F. The least function value so far and
    !     its index are required.

    do 60 j=1,n
        x(j)=dmin1(dmax1(xl(j),xbase(j)+xpt(nf,j)),xu(j))
        if (xpt(nf,j) .eq. sl(j)) x(j)=xl(j)
        if (xpt(nf,j) .eq. su(j)) x(j)=xu(j)
60  continue
    !call calfun (n,x,f)
    f = func%evaluate(x)
    if (iprint .eq. 3) then
        print 70, nf,f,(x(i),i=1,n)
70      format (/4X,'Function number',I6,'    F =',1PD18.10,'    The corresponding X is:'/(2X,5D15.6))
    end if
    fval(nf)=f
    if (nf .eq. 1) then
        fbeg=f
        kopt=1
    else if (f .lt. fval(kopt)) then
        kopt=nf
    end if

    !     Set the nonzero initial elements of BMAT and the quadratic model in the
    !     cases when NF is at most 2*N+1. If NF exceeds N+1, then the positions
    !     of the NF-th and (NF-N)-th interpolation points may be switched, in
    !     order that the function value at the first of them contributes to the
    !     off-diagonal second derivative terms of the initial quadratic model.

    if (nf .le. 2*n+1) then
        if (nf .ge. 2 .and. nf .le. n+1) then
            gopt(nfm)=(f-fbeg)/stepa
            if (npt .lt. nf+n) then
                bmat(1,nfm)=-one/stepa
                bmat(nf,nfm)=one/stepa
                bmat(npt+nfm,nfm)=-half*rhosq
            end if
        else if (nf .ge. n+2) then
            ih=(nfx*(nfx+1))/2
            temp=(f-fbeg)/stepb
            diff=stepb-stepa
            hq(ih)=two*(temp-gopt(nfx))/diff
            gopt(nfx)=(gopt(nfx)*stepb-temp*stepa)/diff
            if (stepa*stepb .lt. zero) then
                if (f .lt. fval(nf-n)) then
                    fval(nf)=fval(nf-n)
                    fval(nf-n)=f
                    if (kopt .eq. nf) kopt=nf-n
                    xpt(nf-n,nfx)=stepb
                    xpt(nf,nfx)=stepa
                end if
            end if
            bmat(1,nfx)=-(stepa+stepb)/(stepa*stepb)
            bmat(nf,nfx)=-half/xpt(nf-n,nfx)
            bmat(nf-n,nfx)=-bmat(1,nfx)-bmat(nf,nfx)
            zmat(1,nfx)=dsqrt(two)/(stepa*stepb)
            zmat(nf,nfx)=dsqrt(half)/rhosq
            zmat(nf-n,nfx)=-zmat(1,nfx)-zmat(nf,nfx)
        end if

        !     Set the off-diagonal second derivatives of the Lagrange functions and
        !     the initial quadratic model.

    else
        ih=(ipt*(ipt-1))/2+jpt
        zmat(1,nfx)=recip
        zmat(nf,nfx)=recip
        zmat(ipt+1,nfx)=-recip
        zmat(jpt+1,nfx)=-recip
        temp=xpt(nf,ipt)*xpt(nf,jpt)
        hq(ih)=(fbeg-fval(ipt+1)-fval(jpt+1)+f)/temp
    end if
    if (nf .lt. npt .and. nf .lt. maxfun) goto 50
    return
    end subroutine prelim


    !**************************************************************************
    ! subroutine rescue
    !**************************************************************************
    subroutine rescue (func,n,npt,xl,xu,iprint,maxfun,xbase,xpt,fval,xopt,gopt,&
        hq,pq,bmat,zmat,ndim,sl,su,nf,delta,kopt,vlag,ptsaux,ptsid,w)

    class(multi_functor), intent(in) :: func        ! function
    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp), intent(in) :: xl
    real(dp), intent(in) :: xu
    integer, intent(in) :: iprint
    integer, intent(in) :: maxfun
    real(dp) :: xbase
    real(dp) :: xpt
    real(dp) :: fval
    real(dp) :: xopt
    real(dp) :: gopt
    real(dp) :: hq
    real(dp) :: pq
    real(dp) :: bmat
    real(dp) :: zmat
    integer, intent(in) :: ndim
    real(dp) :: sl
    real(dp) :: su
    integer, intent(inout) :: nf
    real(dp) :: delta
    integer, intent(inout) :: kopt
    real(dp) :: vlag
    real(dp) :: ptsaux  ! (2,n)
    real(dp) :: ptsid
    real(dp) :: w

    !dimension xl(*),xu(*),xbase(*),xpt(npt,*),fval(*),xopt(*),gopt(*),hq(*),pq(*),&
    !bmat(ndim,*),zmat(npt,*),sl(*),su(*),vlag(*),ptsaux(2,*),ptsid(*),w(*)
    dimension xl(:),xu(:),xbase(:),xpt(:,:),fval(:),xopt(:),gopt(:),hq(:),pq(:),&
        bmat(:,:),zmat(:,:),sl(:),su(:),vlag(:),ptsaux(:,:),ptsid(:),w(:)

    !     The arguments N, NPT, XL, XU, IPRINT, MAXFUN, XBASE, XPT, FVAL, XOPT,
    !       GOPT, HQ, PQ, BMAT, ZMAT, NDIM, SL and SU have the same meanings as
    !       the corresponding arguments of BOBYQB on the entry to RESCUE.
    !     NF is maintained as the number of function calls so far, except that
    !       NF is set to -1 if the value of MAXFUN prevents further progress.
    !     KOPT is maintained so that FVAL(KOPT) is the least calculated function
    !       value. Its correct value must be given on entry. It is updated if a
    !       new least function value is found, but the corresponding changes to
    !       XOPT and GOPT have to be made later by the calling program.
    !     DELTA is the current trust region radius.
    !     VLAG is a working space vector that will be used for the values of the
    !       provisional Lagrange functions at each of the interpolation points.
    !       They are part of a product that requires VLAG to be of length NDIM.
    !     PTSAUX is also a working space array. For J=1,2,...,N, PTSAUX(1,J) and
    !       PTSAUX(2,J) specify the two positions of provisional interpolation
    !       points when a nonzero step is taken along e_J (the J-th coordinate
    !       direction) through XBASE+XOPT, as specified below. Usually these
    !       steps have length DELTA, but other lengths are chosen if necessary
    !       in order to satisfy the given bounds on the variables.
    !     PTSID is also a working space array. It has NPT components that denote
    !       provisional new positions of the original interpolation points, in
    !       case changes are needed to restore the linear independence of the
    !       interpolation conditions. The K-th point is a candidate for change
    !       if and only if PTSID(K) is nonzero. In this case let p and q be the
    !       integer parts of PTSID(K) and (PTSID(K)-p) multiplied by N+1. If p
    !       and q are both positive, the step from XBASE+XOPT to the new K-th
    !       interpolation point is PTSAUX(1,p)*e_p + PTSAUX(1,q)*e_q. Otherwise
    !       the step is PTSAUX(1,p)*e_p or PTSAUX(2,q)*e_q in the cases q=0 or
    !       p=0, respectively.
    !     The first NDIM+NPT elements of the array W are used for working space.
    !     The final elements of BMAT and ZMAT are set in a well-conditioned way
    !       to the values that are appropriate for the new interpolation points.
    !     The elements of GOPT, HQ and PQ are also revised to the values that are
    !       appropriate to the final quadratic model.

    real(dp) :: half,one,zero,sfrac,sumpq,winc,distsq,temp,fbase,beta,denom,dsqmin
    real(dp) :: sval,bsum,vlmxsq,hdiag,den,xp,xq,vquad,f,diff
    integer :: np,nptm,k,j,ih,i,jp,jpn,iw,ip,iq,nrem,kold,knew,kpt,ihp,ihq

    !     Set some constants.

    half=0.5d0
    one=1.0d0
    zero=0.0d0
    np=n+1
    !sfrac=half/dfloat(np)
    sfrac=half/real(np,kind=dp)
    nptm=npt-np

    !     Shift the interpolation points so that XOPT becomes the origin, and set
    !     the elements of ZMAT to zero. The value of SUMPQ is required in the
    !     updating of HQ below. The squares of the distances from XOPT to the
    !     other interpolation points are set at the end of W. Increments of WINC
    !     may be added later to these squares to balance the consideration of
    !     the choice of point that is going to become current.

    sumpq=zero
    winc=zero
    do k=1,npt
        distsq=zero
        do j=1,n
            xpt(k,j)=xpt(k,j)-xopt(j)
            distsq=distsq+xpt(k,j)**2
        end do
        sumpq=sumpq+pq(k)
        w(ndim+k)=distsq
        winc=dmax1(winc,distsq)
        do j=1,nptm
            zmat(k,j)=zero
        end do
    end do

    !     Update HQ so that HQ and PQ define the second derivatives of the model
    !     after XBASE has been shifted to the trust region centre.

    ih=0
    do j=1,n
        w(j)=half*sumpq*xopt(j)
        do k=1,npt
            w(j)=w(j)+pq(k)*xpt(k,j)
        end do
        do i=1,j
            ih=ih+1
            hq(ih)=hq(ih)+w(i)*xopt(j)+w(j)*xopt(i)
        end do
    end do

    !     Shift XBASE, SL, SU and XOPT. Set the elements of BMAT to zero, and
    !     also set the elements of PTSAUX.

    do j=1,n
        xbase(j)=xbase(j)+xopt(j)
        sl(j)=sl(j)-xopt(j)
        su(j)=su(j)-xopt(j)
        xopt(j)=zero
        ptsaux(1,j)=dmin1(delta,su(j))
        ptsaux(2,j)=dmax1(-delta,sl(j))
        if (ptsaux(1,j)+ptsaux(2,j) .lt. zero) then
            temp=ptsaux(1,j)
            ptsaux(1,j)=ptsaux(2,j)
            ptsaux(2,j)=temp
        end if
        if (dabs(ptsaux(2,j)) .lt. half*dabs(ptsaux(1,j))) then
            ptsaux(2,j)=half*ptsaux(1,j)
        end if
        do i=1,ndim
            bmat(i,j)=zero
        end do
    end do
    fbase=fval(kopt)

    !     Set the identifiers of the artificial interpolation points that are
    !     along a coordinate direction from XOPT, and set the corresponding
    !     nonzero elements of BMAT and ZMAT.

    ptsid(1)=sfrac
    do 60 j=1,n
        jp=j+1
        jpn=jp+n
        ptsid(jp)=dble(j)+sfrac
        if (jpn .le. npt) then
            ptsid(jpn)=dble(j)/dble(np)+sfrac
            temp=one/(ptsaux(1,j)-ptsaux(2,j))
            bmat(jp,j)=-temp+one/ptsaux(1,j)
            bmat(jpn,j)=temp+one/ptsaux(2,j)
            bmat(1,j)=-bmat(jp,j)-bmat(jpn,j)
            zmat(1,j)=dsqrt(2.0d0)/dabs(ptsaux(1,j)*ptsaux(2,j))
            zmat(jp,j)=zmat(1,j)*ptsaux(2,j)*temp
            zmat(jpn,j)=-zmat(1,j)*ptsaux(1,j)*temp
        else
            bmat(1,j)=-one/ptsaux(1,j)
            bmat(jp,j)=one/ptsaux(1,j)
            bmat(j+npt,j)=-half*ptsaux(1,j)**2
        end if
60  continue

    !     Set any remaining identifiers with their nonzero elements of ZMAT.

    if (npt .ge. n+np) then
        do k=2*np,npt
            iw=(dble(k-np)-half)/dble(n)
            ip=k-np-iw*n
            iq=ip+iw
            if (iq .gt. n) iq=iq-n
            ptsid(k)=dble(ip)+dble(iq)/dble(np)+sfrac
            temp=one/(ptsaux(1,ip)*ptsaux(1,iq))
            zmat(1,k-np)=temp
            zmat(ip+1,k-np)=-temp
            zmat(iq+1,k-np)=-temp
            zmat(k,k-np)=temp
        end do
    end if
    nrem=npt
    kold=1
    knew=kopt

    !     Reorder the provisional points in the way that exchanges PTSID(KOLD)
    !     with PTSID(KNEW).

80  do j=1,n
        temp=bmat(kold,j)
        bmat(kold,j)=bmat(knew,j)
        bmat(knew,j)=temp
    end do
    do j=1,nptm
        temp=zmat(kold,j)
        zmat(kold,j)=zmat(knew,j)
        zmat(knew,j)=temp
    end do
    ptsid(kold)=ptsid(knew)
    ptsid(knew)=zero
    w(ndim+knew)=zero
    nrem=nrem-1
    if (knew .ne. kopt) then
        temp=vlag(kold)
        vlag(kold)=vlag(knew)
        vlag(knew)=temp

        !     Update the BMAT and ZMAT matrices so that the status of the KNEW-th
        !     interpolation point can be changed from provisional to original. The
        !     branch to label 350 occurs if all the original points are reinstated.
        !     The nonnegative values of W(NDIM+K) are required in the search below.

        call update (n,npt,bmat,zmat,ndim,vlag,beta,denom,knew,w)
        if (nrem .eq. 0) goto 350
        do k=1,npt
            w(ndim+k)=dabs(w(ndim+k))
        end do
    end if

    !     Pick the index KNEW of an original interpolation point that has not
    !     yet replaced one of the provisional interpolation points, giving
    !     attention to the closeness to XOPT and to previous tries with KNEW.

120 dsqmin=zero
    do 130 k=1,npt
        if (w(ndim+k) .gt. zero) then
            if (dsqmin .eq. zero .or. w(ndim+k) .lt. dsqmin) then
                knew=k
                dsqmin=w(ndim+k)
            end if
        end if
130 continue
    if (dsqmin .eq. zero) goto 260

    !     Form the W-vector of the chosen original interpolation point.

    do j=1,n
        w(npt+j)=xpt(knew,j)
    end do
    do k=1,npt
        sval=zero
        if (k .eq. kopt) then
            continue
        else if (ptsid(k) .eq. zero) then
            do j=1,n
                sval=sval+w(npt+j)*xpt(k,j)
            end do
        else
            ip=ptsid(k)
            if (ip .gt. 0) sval=w(npt+ip)*ptsaux(1,ip)
            iq=dble(np)*ptsid(k)-dble(ip*np)
            if (iq .gt. 0) then
                iw=1
                if (ip .eq. 0) iw=2
                sval=sval+w(npt+iq)*ptsaux(iw,iq)
            end if
        end if
        w(k)=half*sval*sval
    end do

    !     Calculate VLAG and BETA for the required updating of the H matrix if
    !     XPT(KNEW,.) is reinstated in the set of interpolation points.

    do k=1,npt
        sval=zero
        do j=1,n
            sval=sval+bmat(k,j)*w(npt+j)
        end do
        vlag(k)=sval
    end do
    beta=zero
    do j=1,nptm
        sval=zero
        do k=1,npt
            sval=sval+zmat(k,j)*w(k)
        end do
        beta=beta-sval*sval
        do k=1,npt
            vlag(k)=vlag(k)+sval*zmat(k,j)
        end do
    end do
    bsum=zero
    distsq=zero
    do j=1,n
        sval=zero
        do k=1,npt
            sval=sval+bmat(k,j)*w(k)
        end do
        jp=j+npt
        bsum=bsum+sval*w(jp)
        do ip=npt+1,ndim
            sval=sval+bmat(ip,j)*w(ip)
        end do
        bsum=bsum+sval*w(jp)
        vlag(jp)=sval
        distsq=distsq+xpt(knew,j)**2
    end do
    beta=half*distsq*distsq+beta-bsum
    vlag(kopt)=vlag(kopt)+one

    !     KOLD is set to the index of the provisional interpolation point that is
    !     going to be deleted to make way for the KNEW-th original interpolation
    !     point. The choice of KOLD is governed by the avoidance of a small value
    !     of the denominator in the updating calculation of UPDATE.

    denom=zero
    vlmxsq=zero
    do k=1,npt
        if (ptsid(k) .ne. zero) then
            hdiag=zero
            do j=1,nptm
                hdiag=hdiag+zmat(k,j)**2
            end do
            den=beta*hdiag+vlag(k)**2
            if (den .gt. denom) then
                kold=k
                denom=den
            end if
        end if
        vlmxsq=dmax1(vlmxsq,vlag(k)**2)
    end do
    if (denom .le. 1.0d-2*vlmxsq) then
        w(ndim+knew)=-w(ndim+knew)-winc
        goto 120
    end if
    goto 80

    !     When label 260 is reached, all the final positions of the interpolation
    !     points have been chosen although any changes have not been included yet
    !     in XPT. Also the final BMAT and ZMAT matrices are complete, but, apart
    !     from the shift of XBASE, the updating of the quadratic model remains to
    !     be done. The following cycle through the new interpolation points begins
    !     by putting the new point in XPT(KPT,.) and by setting PQ(KPT) to zero,
    !     except that a RETURN occurs if MAXFUN prohibits another value of F.

260 do 340 kpt=1,npt
        if (ptsid(kpt) .eq. zero) goto 340
        if (nf .ge. maxfun) then
            nf=-1
            goto 350
        end if
        ih=0
        do j=1,n
            w(j)=xpt(kpt,j)
            xpt(kpt,j)=zero
            temp=pq(kpt)*w(j)
            do i=1,j
                ih=ih+1
                hq(ih)=hq(ih)+temp*w(i)
            end do
        end do
        pq(kpt)=zero
        ip=ptsid(kpt)
        iq=dble(np)*ptsid(kpt)-dble(ip*np)
        if (ip .gt. 0) then
            xp=ptsaux(1,ip)
            xpt(kpt,ip)=xp
        end if
        if (iq .gt. 0) then
            xq=ptsaux(1,iq)
            if (ip .eq. 0) xq=ptsaux(2,iq)
            xpt(kpt,iq)=xq
        end if

        !     Set VQUAD to the value of the current model at the new point.

        vquad=fbase
        if (ip .gt. 0) then
            ihp=(ip+ip*ip)/2
            vquad=vquad+xp*(gopt(ip)+half*xp*hq(ihp))
        end if
        if (iq .gt. 0) then
            ihq=(iq+iq*iq)/2
            vquad=vquad+xq*(gopt(iq)+half*xq*hq(ihq))
            if (ip .gt. 0) then
                iw=max0(ihp,ihq)-iabs(ip-iq)
                vquad=vquad+xp*xq*hq(iw)
            end if
        end if
        do k=1,npt
            temp=zero
            if (ip .gt. 0) temp=temp+xp*xpt(k,ip)
            if (iq .gt. 0) temp=temp+xq*xpt(k,iq)
            vquad=vquad+half*pq(k)*temp*temp
        end do

        !     Calculate F at the new interpolation point, and set DIFF to the factor
        !     that is going to multiply the KPT-th Lagrange function when the model
        !     is updated to provide interpolation to the new function value.

        do 290 i=1,n
            w(i)=dmin1(dmax1(xl(i),xbase(i)+xpt(kpt,i)),xu(i))
            if (xpt(kpt,i) .eq. sl(i)) w(i)=xl(i)
            if (xpt(kpt,i) .eq. su(i)) w(i)=xu(i)
290     continue
        nf=nf+1
        !call calfun (n,w,f)
        ! need to input w(1:n), as w is an assumed-size array
        ! and not an assumed shape array
        f = func%evaluate(w(1:n))
        if (iprint .eq. 3) then
            print 300, nf,f,(w(i),i=1,n)
300         format (/4X,'Function number',I6,'    F =',1PD18.10,'    The corresponding X is:'/(2X,5D15.6))
        end if
        fval(kpt)=f
        if (f .lt. fval(kopt)) kopt=kpt
        diff=f-vquad

        !     Update the quadratic model. The RETURN from the subroutine occurs when
        !     all the new interpolation points are included in the model.

        do i=1,n
            gopt(i)=gopt(i)+diff*bmat(kpt,i)
        end do
        do 330 k=1,npt
            sval=zero
            do j=1,nptm
                sval=sval+zmat(k,j)*zmat(kpt,j)
            end do
            temp=diff*sval
            if (ptsid(k) .eq. zero) then
                pq(k)=pq(k)+temp
            else
                ip=ptsid(k)
                iq=dble(np)*ptsid(k)-dble(ip*np)
                ihq=(iq*iq+iq)/2
                if (ip .eq. 0) then
                    hq(ihq)=hq(ihq)+temp*ptsaux(2,iq)**2
                else
                    ihp=(ip*ip+ip)/2
                    hq(ihp)=hq(ihp)+temp*ptsaux(1,ip)**2
                    if (iq .gt. 0) then
                        hq(ihq)=hq(ihq)+temp*ptsaux(1,iq)**2
                        iw=max0(ihp,ihq)-iabs(iq-ip)
                        hq(iw)=hq(iw)+temp*ptsaux(1,ip)*ptsaux(1,iq)
                    end if
                end if
            end if
330     continue
        ptsid(kpt)=zero
340 continue
350 return
    end subroutine rescue


    !**************************************************************************
    ! subroutine trsbox
    !**************************************************************************
    subroutine trsbox (n,npt,xpt,xopt,gopt,hq,pq,sl,su,delta,xnew,d,gnew,xbdi,s,hs,hred,dsq,crvmin)

    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp) :: xpt
    real(dp) :: xopt
    real(dp) :: gopt
    real(dp) :: hq
    real(dp) :: pq
    real(dp) :: sl
    real(dp) :: su
    real(dp) :: delta
    real(dp) :: xnew
    real(dp) :: d
    real(dp) :: gnew
    real(dp) :: xbdi
    real(dp) :: s
    real(dp) :: hs
    real(dp) :: hred
    real(dp) :: dsq
    real(dp) :: crvmin

    dimension xpt(:,:),xopt(:),gopt(:),hq(:),pq(:),sl(:),su(:),xnew(:),d(:),gnew(:),xbdi(:),s(:),hs(:),hred(:)

    !     The arguments N, NPT, XPT, XOPT, GOPT, HQ, PQ, SL and SU have the same
    !        meanings as the corresponding arguments of BOBYQB.
    !      DELTA is the trust region radius for the present calculation, which
    !        seeks a small value of the quadratic model within distance DELTA of
    !        XOPT subject to the bounds on the variables.
    !      XNEW will be set to a new vector of variables that is approximately
    !        the one that minimizes the quadratic model within the trust region
    !        subject to the SL and SU constraints on the variables. It satisfies
    !        as equations the bounds that become active during the calculation.
    !      D is the calculated trial step from XOPT, generated iteratively from an
    !        initial value of zero. Thus XNEW is XOPT+D after the final iteration.
    !      GNEW holds the gradient of the quadratic model at XOPT+D. It is updated
    !        when D is updated.
    !      XBDI is a working space vector. For I=1,2,...,N, the element XBDI(I) is
    !        set to -1.0, 0.0, or 1.0, the value being nonzero if and only if the
    !        I-th variable has become fixed at a bound, the bound being SL(I) or
    !        SU(I) in the case XBDI(I)=-1.0 or XBDI(I)=1.0, respectively. This
    !        information is accumulated during the construction of XNEW.
    !      The arrays S, HS and HRED are also used for working space. They hold the
    !        current search direction, and the changes in the gradient of Q along S
    !        and the reduced D, respectively, where the reduced D is the same as D,
    !        except that the components of the fixed variables are zero.
    !      DSQ will be set to the square of the length of XNEW-XOPT.
    !      CRVMIN is set to zero if D reaches the trust region boundary. Otherwise
    !        it is set to the least curvature of H that occurs in the conjugate
    !        gradient searches that are not restricted by any constraints. The
    !        value CRVMIN=-1.0D0 is set, however, if all of these searches are
    !        constrained.
    !
    !      A version of the truncated conjugate gradient is applied. If a line
    !      search is restricted by a constraint, then the procedure is restarted,
    !      the values of the variables that are at their bounds being fixed. If
    !      the trust region boundary is reached, then further changes may be made
    !      to D, each one being in the two dimensional space that is spanned
    !      by the current D and the gradient of Q at XOPT+D, staying on the trust
    !      region boundary. Termination occurs when the reduction in Q seems to
    !      be close to the greatest reduction that can be achieved.

    real(dp) :: half,one,onemin,zero,sqstp,delsq,qred,beta,stepsq,gredsq,resid,ds,shs,temp
    real(dp) :: blen,stplen,xsum,sdec,ggsav,dredsq,dredg,sredg,angbd,tempa,tempb,ratio
    real(dp) :: ssq,xsav,dhs,dhd,redmax,redsav,angt,sth,rednew,rdprev,rdnext,cth
    integer :: iterc,nact,i,itermax,iact,itcsav,isav,iu,ih,j,k

    !     Set some constants.

    half=0.5d0
    one=1.0d0
    onemin=-1.0d0
    zero=0.0d0

    !     The sign of GOPT(I) gives the sign of the change to the I-th variable
    !     that will reduce Q from its value at XOPT. Thus XBDI(I) shows whether
    !     or not to fix the I-th variable at one of its bounds initially, with
    !     NACT being set to the number of fixed variables. D and GNEW are also
    !     set for the first iteration. DELSQ is the upper bound on the sum of
    !     squares of the free variables. QRED is the reduction in Q so far.

    iterc=0
    nact=0
    sqstp=zero
    do i=1,n
        xbdi(i)=zero
        if (xopt(i) .le. sl(i)) then
            if (gopt(i) .ge. zero) xbdi(i)=onemin
        else if (xopt(i) .ge. su(i)) then
            if (gopt(i) .le. zero) xbdi(i)=one
        end if
        if (xbdi(i) .ne. zero) nact=nact+1
        d(i)=zero
        gnew(i)=gopt(i)
    end do
    delsq=delta*delta
    qred=zero
    crvmin=onemin

    !     Set the next search direction of the conjugate gradient method. It is
    !     the steepest descent direction initially and when the iterations are
    !     restarted because a variable has just been fixed by a bound, and of
    !     course the components of the fixed variables are zero. ITERMAX is an
    !     upper bound on the indices of the conjugate gradient iterations.

20  beta=zero
30  stepsq=zero
    do i=1,n
        if (xbdi(i) .ne. zero) then
            s(i)=zero
        else if (beta .eq. zero) then
            s(i)=-gnew(i)
        else
            s(i)=beta*s(i)-gnew(i)
        end if
        stepsq=stepsq+s(i)**2
    end do
    if (stepsq .eq. zero) goto 190
    if (beta .eq. zero) then
        gredsq=stepsq
        itermax=iterc+n-nact
    end if
    if (gredsq*delsq .le. 1.0d-4*qred*qred) go to 190

    !     Multiply the search direction by the second derivative matrix of Q and
    !     calculate some scalars for the choice of steplength. Then set BLEN to
    !     the length of the the step to the trust region boundary and STPLEN to
    !     the steplength, ignoring the simple bounds.

    goto 210
50  resid=delsq
    ds=zero
    shs=zero
    do 60 i=1,n
        if (xbdi(i) .eq. zero) then
            resid=resid-d(i)**2
            ds=ds+s(i)*d(i)
            shs=shs+s(i)*hs(i)
        end if
60  continue
    if (resid .le. zero) goto 90
    temp=dsqrt(stepsq*resid+ds*ds)
    if (ds .lt. zero) then
        blen=(temp-ds)/stepsq
    else
        blen=resid/(temp+ds)
    end if
    stplen=blen
    if (shs .gt. zero) then
        stplen=dmin1(blen,gredsq/shs)
    end if


    !     Reduce STPLEN if necessary in order to preserve the simple bounds,
    !     letting IACT be the index of the new constrained variable.

    iact=0
    do 70 i=1,n
        if (s(i) .ne. zero) then
            xsum=xopt(i)+d(i)
            if (s(i) .gt. zero) then
                temp=(su(i)-xsum)/s(i)
            else
                temp=(sl(i)-xsum)/s(i)
            end if
            if (temp .lt. stplen) then
                stplen=temp
                iact=i
            end if
        end if
70  continue

    !     Update CRVMIN, GNEW and D. Set SDEC to the decrease that occurs in Q.

    sdec=zero
    if (stplen .gt. zero) then
        iterc=iterc+1
        temp=shs/stepsq
        if (iact .eq. 0 .and. temp .gt. zero) then
            crvmin=dmin1(crvmin,temp)
            if (crvmin .eq. onemin) crvmin=temp
        end if
        ggsav=gredsq
        gredsq=zero
        do i=1,n
            gnew(i)=gnew(i)+stplen*hs(i)
            if (xbdi(i) .eq. zero) gredsq=gredsq+gnew(i)**2
            d(i)=d(i)+stplen*s(i)
        end do
        sdec=dmax1(stplen*(ggsav-half*stplen*shs),zero)
        qred=qred+sdec
    end if

    !     Restart the conjugate gradient method if it has hit a new bound.

    if (iact .gt. 0) then
        nact=nact+1
        xbdi(iact)=one
        if (s(iact) .lt. zero) xbdi(iact)=onemin
        delsq=delsq-d(iact)**2
        if (delsq .le. zero) goto 90
        goto 20
    end if

    !     If STPLEN is less than BLEN, then either apply another conjugate
    !     gradient iteration or RETURN.

    if (stplen .lt. blen) then
        if (iterc .eq. itermax) goto 190
        if (sdec .le. 0.01d0*qred) goto 190
        beta=gredsq/ggsav
        goto 30
    end if
90  crvmin=zero

    !     Prepare for the alternative iteration by calculating some scalars and
    !     by multiplying the reduced D by the second derivative matrix of Q.

100 if (nact .ge. n-1) goto 190
    dredsq=zero
    dredg=zero
    gredsq=zero
    do 110 i=1,n
        if (xbdi(i) .eq. zero) then
            dredsq=dredsq+d(i)**2
            dredg=dredg+d(i)*gnew(i)
            gredsq=gredsq+gnew(i)**2
            s(i)=d(i)
        else
            s(i)=zero
        end if
110 continue
    itcsav=iterc
    goto 210

    !     Let the search direction S be a linear combination of the reduced D
    !     and the reduced G that is orthogonal to the reduced D.

120 iterc=iterc+1
    temp=gredsq*dredsq-dredg*dredg
    if (temp .le. 1.0d-4*qred*qred) goto 190
    temp=dsqrt(temp)
    do 130 i=1,n
        if (xbdi(i) .eq. zero) then
            s(i)=(dredg*d(i)-dredsq*gnew(i))/temp
        else
            s(i)=zero
        end if
130 continue
    sredg=-temp

    !     By considering the simple bounds on the variables, calculate an upper
    !     bound on the tangent of half the angle of the alternative iteration,
    !     namely ANGBD, except that, if already a free variable has reached a
    !     bound, there is a branch back to label 100 after fixing that variable.

    angbd=one
    iact=0
    do 140 i=1,n
        if (xbdi(i) .eq. zero) then
            tempa=xopt(i)+d(i)-sl(i)
            tempb=su(i)-xopt(i)-d(i)
            if (tempa .le. zero) then
                nact=nact+1
                xbdi(i)=onemin
                goto 100
            else if (tempb .le. zero) then
                nact=nact+1
                xbdi(i)=one
                goto 100
            end if
            ratio=one
            ssq=d(i)**2+s(i)**2
            temp=ssq-(xopt(i)-sl(i))**2
            if (temp .gt. zero) then
                temp=dsqrt(temp)-s(i)
                if (angbd*temp .gt. tempa) then
                    angbd=tempa/temp
                    iact=i
                    xsav=onemin
                end if
            end if
            temp=ssq-(su(i)-xopt(i))**2
            if (temp .gt. zero) then
                temp=dsqrt(temp)+s(i)
                if (angbd*temp .gt. tempb) then
                    angbd=tempb/temp
                    iact=i
                    xsav=one
                end if
            end if
        end if
140 continue

    !     Calculate HHD and some curvatures for the alternative iteration.

    goto 210
150 shs=zero
    dhs=zero
    dhd=zero
    do 160 i=1,n
        if (xbdi(i) .eq. zero) then
            shs=shs+s(i)*hs(i)
            dhs=dhs+d(i)*hs(i)
            dhd=dhd+d(i)*hred(i)
        end if
160 continue

    !     Seek the greatest reduction in Q for a range of equally spaced values
    !     of ANGT in [0,ANGBD], where ANGT is the tangent of half the angle of
    !     the alternative iteration.

    redmax=zero
    isav=0
    redsav=zero
    iu=17.0d0*angbd+3.1d0
    do i=1,iu
        angt=angbd*dble(i)/dble(iu)
        sth=(angt+angt)/(one+angt*angt)
        temp=shs+angt*(angt*dhd-dhs-dhs)
        rednew=sth*(angt*dredg-sredg-half*sth*temp)
        if (rednew .gt. redmax) then
            redmax=rednew
            isav=i
            rdprev=redsav
        else if (i .eq. isav+1) then
            rdnext=rednew
        end if
        redsav=rednew
    end do

    !     Return if the reduction is zero. Otherwise, set the sine and cosine
    !     of the angle of the alternative iteration, and calculate SDEC.

    if (isav .eq. 0) goto 190
    if (isav .lt. iu) then
        temp=(rdnext-rdprev)/(redmax+redmax-rdprev-rdnext)
        angt=angbd*(dble(isav)+half*temp)/dble(iu)
    end if
    cth=(one-angt*angt)/(one+angt*angt)
    sth=(angt+angt)/(one+angt*angt)
    temp=shs+angt*(angt*dhd-dhs-dhs)
    sdec=sth*(angt*dredg-sredg-half*sth*temp)
    if (sdec .le. zero) goto 190

    !     Update GNEW, D and HRED. If the angle of the alternative iteration
    !     is restricted by a bound on a free variable, that variable is fixed
    !     at the bound.

    dredg=zero
    gredsq=zero
    do i=1,n
        gnew(i)=gnew(i)+(cth-one)*hred(i)+sth*hs(i)
        if (xbdi(i) .eq. zero) then
            d(i)=cth*d(i)+sth*s(i)
            dredg=dredg+d(i)*gnew(i)
            gredsq=gredsq+gnew(i)**2
        end if
        hred(i)=cth*hred(i)+sth*hs(i)
    end do
    qred=qred+sdec
    if (iact .gt. 0 .and. isav .eq. iu) then
        nact=nact+1
        xbdi(iact)=xsav
        goto 100
    end if

    !     If SDEC is sufficiently small, then RETURN after setting XNEW to
    !     XOPT+D, giving careful attention to the bounds.

    if (sdec .gt. 0.01d0*qred) goto 120
190 dsq=zero
    do i=1,n
        xnew(i)=dmax1(dmin1(xopt(i)+d(i),su(i)),sl(i))
        if (xbdi(i) .eq. onemin) xnew(i)=sl(i)
        if (xbdi(i) .eq. one) xnew(i)=su(i)
        d(i)=xnew(i)-xopt(i)
        dsq=dsq+d(i)**2
    end do
    return

    !     The following instructions multiply the current S-vector by the second
    !     derivative matrix of the quadratic model, putting the product in HS.
    !     They are reached from three different parts of the software above and
    !     they can be regarded as an external subroutine.

210 ih=0
    do j=1,n
        hs(j)=zero
        do i=1,j
            ih=ih+1
            if (i .lt. j) hs(j)=hs(j)+hq(ih)*s(i)
            hs(i)=hs(i)+hq(ih)*s(j)
        end do
    end do
    do 250 k=1,npt
        if (pq(k) .ne. zero) then
            temp=zero
            do j=1,n
                temp=temp+xpt(k,j)*s(j)
            end do
            temp=temp*pq(k)
            do i=1,n
                hs(i)=hs(i)+temp*xpt(k,i)
            end do
        end if
250 continue
    if (crvmin .ne. zero) goto 50
    if (iterc .gt. itcsav) goto 150
    do i=1,n
        hred(i)=hs(i)
    end do
    goto 120
    end subroutine trsbox


    !**************************************************************************
    ! subroutine update
    !**************************************************************************
    subroutine update (n,npt,bmat,zmat,ndim,vlag,beta,denom,knew,w)

    integer, intent(in) :: n
    integer, intent(in) :: npt
    real(dp) :: bmat
    real(dp) :: zmat
    integer, intent(in) :: ndim
    real(dp) :: vlag
    real(dp) :: beta
    real(dp) :: denom
    integer :: knew
    real(dp) :: w

    dimension bmat(:,:),zmat(:,:),vlag(:),w(:)

    !     The arrays BMAT and ZMAT are updated, as required by the new position
    !     of the interpolation point that has the index KNEW. The vector VLAG has
    !     N+NPT components, set on entry to the first NPT and last N components
    !     of the product Hw in equation (4.11) of the Powell (2006) paper on
    !     NEWUOA. Further, BETA is set on entry to the value of the parameter
    !     with that name, and DENOM is set to the denominator of the updating
    !     formula. Elements of ZMAT may be treated as zero if their moduli are
    !     at most ZTEST. The first NDIM elements of W are used for working space.

    real(dp) :: one,zero,ztest,temp,tempa,tempb,alpha,tau
    integer :: nptm,k,j,jl,i,jp

    !     Set some constants.

    one=1.0d0
    zero=0.0d0
    nptm=npt-n-1
    ztest=zero
    do k=1,npt
        do j=1,nptm
            ztest=dmax1(ztest,dabs(zmat(k,j)))
        end do
    end do
    ztest=1.0d-20*ztest

    !     Apply the rotations that put zeros in the KNEW-th row of ZMAT.

    jl=1
    do 30 j=2,nptm
        if (dabs(zmat(knew,j)) .gt. ztest) then
            temp=dsqrt(zmat(knew,1)**2+zmat(knew,j)**2)
            tempa=zmat(knew,1)/temp
            tempb=zmat(knew,j)/temp
            do i=1,npt
                temp=tempa*zmat(i,1)+tempb*zmat(i,j)
                zmat(i,j)=tempa*zmat(i,j)-tempb*zmat(i,1)
                zmat(i,1)=temp
            end do
        end if
        zmat(knew,j)=zero
30  continue

    !     Put the first NPT components of the KNEW-th column of HLAG into W,
    !     and calculate the parameters of the updating formula.

    do 40 i=1,npt
        w(i)=zmat(knew,1)*zmat(i,1)
40  continue
    alpha=w(knew)
    tau=vlag(knew)
    vlag(knew)=vlag(knew)-one

    !     Complete the updating of ZMAT.

    temp=dsqrt(denom)
    tempb=zmat(knew,1)/temp
    tempa=tau/temp
    do i=1,npt
        zmat(i,1)=tempa*zmat(i,1)-tempb*vlag(i)
    end do

    !     Finally, update the matrix BMAT.

    do 60 j=1,n
        jp=npt+j
        w(jp)=bmat(knew,j)
        tempa=(alpha*vlag(jp)-tau*w(jp))/denom
        tempb=(-beta*w(jp)-tau*vlag(jp))/denom
        do i=1,jp
            bmat(i,j)=bmat(i,j)+tempa*vlag(i)+tempb*w(i)
            if (i .gt. npt) bmat(jp,i-npt)=bmat(i,j)
        end do
60  continue
    return
    end subroutine update



    end module powell_bobyqa


