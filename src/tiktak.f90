
    ! TikTak Global Optimization Algorithm
    !
    ! This is an implementation of the Tiktak global
    ! optimization algorithm, which was originally
    ! developed by Fatih Guvenen.
    ! Original Fortran code is here:
    ! https://github.com/serdarozkan/TikTak
    !
    ! Adapted by Patrick Macnamara
    ! https://sites.google.com/site/pmacnama/

    module tiktak_mod
    use function_types
    use sobol
    use powell_bobyqa
    use dfbols
    use min_tools
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: tiktak, tiktak_opts

    ! Type contains options for local minimization algorithm
    type tiktak_opts
        ! USE with NELDER MEAD
        real(dp) :: xtol, ftol
        real(dp) :: xtol_final, ftol_final
        ! USE with BOBYQA / BOBYQA-LM Hybrid
        integer :: npt, iprint_loc
        real(dp) :: rhobeg,rhoend,rhoend_final
        ! USE WITH ALL ALGORITHMS
        integer :: maxfun        ! max # of function evaluations by each
                                 ! local min algorithm
        integer :: iprint        ! Controls printing of info to screen
        integer :: num_sobol_pts ! number of Sobol points, ideally should scale
                                 ! with the dimensionsality of the problem
                                 ! num_sobol_pts approximately 5*n?
        integer :: num_best_pts  ! number of points to select from Sobol points
                                 ! (approximately 10% of num_sobol_pts)
        integer :: alg           ! Algorithm to use for local minimization
                                 ! alg = 1: Nelder Mead
                                 ! alg = 2: BOBYQA
                                 ! alg = 3: BOBYQA-LM Hybrid
    end type tiktak_opts

    ! overload tiktak subroutines
    interface tiktak
    module procedure tiktak_general, tiktak_leastsquares
    end interface

    contains

    !**************************************************************************
    ! function tiktak_general
    !**************************************************************************
    ! Use with general non-linear functions
    function tiktak_general(fcn,n,x,lb,ub,opts,eflag,nf) result(f)
    class(multi_functor), intent(in) :: fcn
    integer, intent(in) :: n
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: lb, ub

    type(tiktak_opts), intent(in) :: opts
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    real(dp), dimension(:), allocatable :: fvec
    integer :: m

    if (opts%alg /= 1 .and. opts%alg /= 2) then
        ! this should only be used with Nelder Mead / BOBYQA
        print *, "Tiktak: Mismatch function type and algorithm option"
        return
    end if

    ! call core routine
    ! fvec not allocated, m undefined (these will be unused)
    f = tiktak_core(fcn,n,m,x,lb,ub,fvec,opts,eflag,nf)

    end function tiktak_general

    !**************************************************************************
    ! function tiktak_leastsquares
    !**************************************************************************
    ! Use with minimization of sum of squares
    function tiktak_leastsquares(fcn,n,m,x,lb,ub,fvec,opts,eflag,nf) result(f)
    class(multi_vfunctor), intent(in) :: fcn
    integer, intent(in) :: n, m
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: lb, ub
    real(dp), intent(out), dimension(m) :: fvec
    type(tiktak_opts), intent(in) :: opts
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    if (opts%alg /= 3) then
        ! this function should only be used with BOBYQA-LM hybrid algorithm
        print *, "Tiktak: Mismatch function type and algorithm option"
    end if

    ! call core routine
    f = tiktak_core(fcn,n,m,x,lb,ub,fvec,opts,eflag,nf)

    end function tiktak_leastsquares

    !**************************************************************************
    ! function tiktak_core
    !**************************************************************************
    ! Core routine that implements the Tiktak algorithm.
    function tiktak_core(fcn,n,m,x,lb,ub,fvec,opts,eflag,nf) result(f)
    class(*), intent(in) :: fcn
    integer, intent(in) :: n, m
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: lb, ub
    real(dp), intent(out), dimension(m) :: fvec
    type(tiktak_opts), intent(in) :: opts
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    ! local variables
    real(dp), dimension(:), allocatable :: lb_adj, ub_adj
    real(dp), dimension(:), allocatable :: x0, fv, fv_best
    real(dp), dimension(:,:), allocatable :: pts, pts_best
    logical, dimension(:), allocatable :: fv_valid

    real(dp) :: f_j, wgt
    integer :: i, j
    integer :: eflag_j, nf_j
    integer :: num_sobol_pts, num_best_pts, alg, maxfun, iprint
    logical :: bounds_fail, solve_final, valid

    ! set parameters
    num_sobol_pts = opts%num_sobol_pts
    num_best_pts  = opts%num_best_pts
    alg           = opts%alg
    maxfun        = opts%maxfun
    iprint        = opts%iprint

    ! -------------------------------------------

    ! perform checks
    if (num_best_pts < 1) then
        print *, "TIKTAK: num_best_pts < 1"
        eflag = -1
        return
    else if (num_sobol_pts < num_best_pts) then
        print *, "TIKTAK: num_sobol_pts < num_best_pts"
        eflag = -2
        return
    end if
    if (alg < 1 .or. alg > 3) then
        print *, "TIKTAK: Invalid algorithm option"
        eflag = -3
        return
    end if

    ! -------------------------------------------
    if (opts%alg == 1 .and. iprint >= 2) then
        print *, "--------------------------------------------------"
        print *, "TIKTAK is using NELDER-MEAD for Local Minimization"
        print *, "--------------------------------------------------"
    else if (opts%alg == 2 .and. iprint >= 2) then
        print *, "--------------------------------------------------"
        print *, "TIKTAK is using BOBYQA for Local Minimization"
        print *, "--------------------------------------------------"
    else if (opts%alg == 3 .and. iprint >= 2) then
        print *, "--------------------------------------------------"
        print *, "TIKTAK is using BOBYQA-LM for Local Minimization"
        print *, "--------------------------------------------------"
    end if

    ! -------------------------------------------

    ! allocate memory
    allocate ( lb_adj(n), ub_adj(n), x0(n) )
    allocate ( pts(n, num_sobol_pts), fv(num_sobol_pts) )
    allocate ( pts_best(n, num_best_pts), fv_best(num_best_pts), fv_valid(num_best_pts) )

    if (alg == 1) then
        ! Nelder Mead only requires initial point satisfy the bounds
        lb_adj = lb
        ub_adj = ub
    else if (alg == 2 .or. alg == 3) then
        ! BOBYQA algorithm requires that ub_adj(i) - lb_adj(i) >= 2*RHOBEG
        ! So overall this requires that ub(i) - lb(i) >= 4*RHOBEG
        bounds_fail = .false.
        do i = 1,n
            lb_adj(i) = lb(i) + opts%rhobeg
            ub_adj(i) = ub(i) - opts%rhobeg
            if (ub_adj(i) - lb_adj(i) < 2.0_dp*opts%rhobeg) then
                bounds_fail = .true.
            end if
        end do

        if (bounds_fail) then
            print *, "TIKTAK: Need ub(i)-lb(i) >= 4*RHOBEG"
            eflag = -4
            return
        end if
    end if

    ! -------------------------------------------

    ! initializations
    nf = 0
    eflag = 1

    ! -------------------------------------------

    if (iprint >= 2) then
        print *, "--------------------------------------------------"
        print *, "TIKTAK INITIAL PHASE"
        print *, "Solve for local minimum given initial guess."
        print *, "--------------------------------------------------"
    end if

    ! Solve model at initial guess
    ! after this x = current best point, f = best function value
    ! Solve in this order to ensure that function is
    ! (1) evaluated at the initial guess first, and
    ! (2) the function is not evaluated at the same point twice.
    f = tiktak_local_min(fcn,n,m,x,lb,ub,fvec,opts,.false.,eflag_j,nf_j)
    nf = nf + nf_j
    if (eflag_j /= 1) eflag = 0
    if (iprint >= 2) call print_best_point(n, nf, f, x)

    ! -------------------------------------------

    if (num_best_pts > 0) then

        ! only need to generate and evaluate Sobol points if
        ! we plan to keep some of them
        ! If num_best_pts == 0, then overall this algorithm will essentially
        ! reduce to a local minimization

        if (iprint >= 2) then
            print *, "--------------------------------------------------"
            print *, "TIKTAK INITIAL PHASE"
            print *, "Evaluate function at Sobol points"
            print *, "and identify the best points."
            print *, "--------------------------------------------------"
        end if

        ! generate Sobol points
        call i4_sobol_generate(n, num_sobol_pts, 1, pts )
        do j = 1,num_sobol_pts
            do i = 1,n
                pts(i,j) = lb_adj(i) + pts(i,j) * (ub_adj(i)-lb_adj(i))
            end do
        end do

        ! Evaluate function at each Sobol point
        do j = 1,num_sobol_pts
            fv(j) = tiktak_function_eval(fcn, pts(:,j), fvec)
            nf = nf + 1
        end do

        ! keep only the best Sobol points and
        ! sort the best function values in ascending order
        call find_best_sobol_points(num_sobol_pts, num_best_pts, iprint, &
            pts, fv, pts_best, fv_best, fv_valid)

        ! print the best Sobol points to the screen
        if (iprint >= 3) then
            do j = 1,num_best_pts
                print '(4X)'
                print '(4X, "Sobol point =",I6, "/",I6)', j, num_best_pts
                print '(4X, "Value of F = ",1PD23.15)', fv_best(j)
                print '(4X, "The corresponding X is:"/(2X,5D15.6))', (pts_best(i,j),i=1,n)
            end do
        end if
    else
        if (iprint >= 2) then
            print *, "--------------------------------------------------"
            print *, "TIKTAK INITIAL PHASE"
            print *, "No Sobol points desired."
            print *, "--------------------------------------------------"
        end if
    end if

    ! -------------------------------------------

    ! now perform re-starts
    do j = 1,num_best_pts

        if (iprint >= 2) then
            print *, "--------------------------------------------------"
            print *, "TIKTAK MAIN PHASE"
            print *, "Solve for local minimum given new initial guess."
            print *, j, "/", num_best_pts
            print *, "--------------------------------------------------"
        end if

        ! initial guess is a convex combination of Sobol point
        ! and the best parameter found so far
        ! wgt = weight on the best point found so far; this will get closer to 1 as j increases.
        wgt = min( max(0.10_dp, sqrt(real(j,kind=dp)/real(num_best_pts,kind=dp))), 0.95_dp )
        x0 = (1.0_dp-wgt)*pts_best(:,j) + wgt*x
        valid = fv_valid(j)

        ! call local minimization algorithm
        if (valid) then
            f_j = tiktak_local_min(fcn,n,m,x0,lb,ub,fvec,opts,.false.,eflag_j,nf_j)
            nf = nf + nf_j
            if (eflag_j /= 1) eflag = 0
        else
            f_j = huge(0.0_dp)
        end if

        ! update estimate of best point
        if (f_j < f) then
            f = f_j
            x = x0
        end if

        if (iprint >= 2) call print_best_point(n, nf, f, x)

    end do

    ! -------------------------------------------

    ! Solve using lower tolerance w/ local solver, if desired
    solve_final = .false.
    if (alg == 1) then
        solve_final = opts%xtol_final < opts%xtol .or. opts%ftol_final < opts%ftol
    elseif (alg == 2 .or. alg == 3) then
        solve_final = opts%rhoend_final < opts%rhoend
    end if

    if (solve_final) then

        if (iprint >= 2) then
            print *, "--------------------------------------------------"
            print *, "TIKTAK FINAL PHASE"
            print *, "Solve for local minimum with lower tolerance."
            print *, "--------------------------------------------------"
        end if

        ! solve for local min one last time, 
        ! starting from x (the best estimate so far)
        f = tiktak_local_min(fcn,n,m,x,lb,ub,fvec,opts,.true.,eflag_j,nf_j)
        nf = nf + nf_j
        if (eflag_j /= 1) eflag = 0

    end if

    ! Print final result
    if (iprint >= 1) call print_best_point(n, nf, f, x)

    end function tiktak_core

    !**************************************************************************
    ! function tiktak_function_eval
    !**************************************************************************
    function tiktak_function_eval(fcn, x, fvec) result(f)
    class(*), intent(in) :: fcn
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(inout) :: fvec
    real(dp) :: f ! output

    select type (fcn)
    class is (multi_functor)
        f = fcn%evaluate(x)
    class is (multi_vfunctor)
        call fcn%evaluate(x,fvec)
        f = dot_product(fvec, fvec)
    class default
        print *, "tiktak_function_eval: invalid type"
        STOP
    end select

    end function tiktak_function_eval

    !**************************************************************************
    ! function tiktak_local_min
    !**************************************************************************
    function tiktak_local_min(fcn,n,m,x,lb,ub,fvec,opts,final_stage,eflag_j,nf_j) result(f_j)
    class(*), intent(in) :: fcn
    integer, intent(in) :: n, m
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: lb, ub
    real(dp), intent(inout), dimension(m) :: fvec
    type(tiktak_opts), intent(in) :: opts
    logical, intent(in) :: final_stage ! indicator for whether alg is in final stage
    integer, intent(out) :: eflag_j, nf_j
    real(dp) :: f_j ! output

    real(dp) :: xtol, ftol
    real(dp) :: rhobeg, rhoend

    select type (fcn)
    class is (multi_functor)

        if (opts%alg == 1) then
            ! NELDER MEAD
            xtol = merge(opts%xtol_final, opts%xtol, final_stage)
            ftol = merge(opts%ftol_final, opts%ftol, final_stage)
            f_j = amoeba_bc3(fcn,n,x,lb,ub,xtol,ftol,opts%maxfun,eflag_j,nf_j)
        elseif (opts%alg == 2) then
            ! BOBYQA
            rhobeg = opts%rhobeg
            rhoend = merge(opts%rhoend_final, opts%rhoend, final_stage)
            f_j = bobyqa(fcn,n,opts%npt,x,lb,ub,rhobeg,rhoend,opts%iprint_loc,opts%maxfun,eflag_j,nf_j)
        else
            print *, "TIKTAK: Invalid combination of function type and algorithm"
            f_j = -1.0_dp; eflag_j = -10; nf_j = 0;
            STOP
        end if

    class is (multi_vfunctor)

        if (opts%alg == 3) then
            ! BOBYQA-LM Hybrid
            rhobeg = opts%rhobeg
            rhoend = merge(opts%rhoend_final, opts%rhoend, final_stage)
            f_j = bobyqa_h(fcn,n,m,opts%npt,x,lb,ub,fvec,&
                rhobeg,rhoend,opts%iprint_loc,opts%maxfun,eflag_j,nf_j)
        else
            print *, "TIKTAK: Invalid combination of function type and algorithm"
            f_j = -1.0_dp; eflag_j = -10; nf_j = 0;
            STOP
        end if

    class default
        print *, "tiktak_local_min: invalid type"
        STOP
    end select

    end function tiktak_local_min

    !**************************************************************************
    ! subroutine print_best_point
    !**************************************************************************
    subroutine print_best_point(n, nf, f, x)
    integer, intent(in) :: n, nf
    real(dp), intent(in) :: f
    real(dp), dimension(:), intent(in) :: x

    integer :: i

    print 100
    print 110
    print 120, nf
    print 130, f
    print 140, (x(i),i=1,n)

100 format (4X)
110 format (4X,'TIKTAK Summary:')
120 format (4X,'Number of function values =',I6)
130 format (4X,'Least value of F =',1PD23.15,9X)
140 format (4X,'The corresponding X is:'/(2X,5D15.6))

    end subroutine print_best_point

    !**************************************************************************
    ! subroutine find_best_sobol_points
    !**************************************************************************
    subroutine find_best_sobol_points(n_pts, n_best, iprint, pts, fv, &
        pts_best, fv_best, fv_valid)
    integer, intent(in) :: n_pts, n_best, iprint
    real(dp), dimension(:,:), intent(in) :: pts
    real(dp), dimension(:), intent(in) :: fv
    real(dp), dimension(:,:), intent(out) :: pts_best
    real(dp), dimension(:), intent(out) :: fv_best
    logical, dimension(:), intent(out) :: fv_valid

    logical, dimension(:), allocatable :: pt_not_selected, pt_valid
    real(dp) :: fv_min
    integer :: j, jj, j_min, num_valid_pts

    if (n_best > n_pts) then
        print *, "TIKTAK: n_best > n_pts"
        STOP
    end if

    ! allocate memory
    allocate (pt_not_selected(n_pts), pt_valid(n_pts))

    ! initialize all elemnts to true
    pt_not_selected = .true.

    ! loop through all points and check for Inf or NaN
    pt_valid = .true.
    num_valid_pts = 0
    do jj = 1,n_pts
        if (fv(jj) /= fv(jj)) then
            ! NaN encountered
            pt_valid(jj) = .false.
            if (iprint >= 1) then
                print *, "TIKTAK WARNING: Encountered NaN"
            end if
        else if (fv(jj) > huge(0.0_dp)) then
            ! +Inf encountered
            pt_valid(jj) = .false.
            if (iprint >= 1) then
                print *, "TIKTAK WARNING: Encountered Infinity"
            end if
        else
            num_valid_pts = num_valid_pts + 1
        end if
    end do

    ! Make sure we have enough valid points
    if (num_valid_pts < n_best) then
        ! Not enough valid points
        if (iprint >= 1) then
            print *, "TIKTAK: Not enough valid Sobol points!"
        end if
    end if

    ! Find the n_best points, ordered from best to worst
    do j = 1,n_best
        ! find the best remaining point

        ! initializations
        fv_min = huge(0.0_dp)
        j_min = 0

        ! loop through all points (not selected)
        ! and identify the lowest remaining point
        do jj = 1,n_pts
            if ( pt_not_selected(jj) .and. pt_valid(jj) .and. fv(jj) < fv_min ) then
                j_min = jj ! keep track of lowest function value
                fv_min = fv(jj)
            end if
        end do

        ! update information for the j-th best point
        if (j_min > 0) then
            pt_not_selected(j_min) = .false.
            fv_best(j) = fv(j_min)
            pts_best(:,j) = pts(:,j_min)
            fv_valid(j) = .true.
        else
            ! unable to find a suitable point
            fv_best(j) = -1.0_dp
            pts_best(:,j) = 0.0_dp
            fv_valid(j) = .false.
        end if
    end do

    end subroutine find_best_sobol_points

    end module tiktak_mod

