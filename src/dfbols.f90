    ! This module contains the Fortran implementation of the derivative-free
    ! algorithm for least squares minimization.
    !
    ! DFBOLS - Derivative-Free Least Squares with Bound Constraints
    ! This is a hybrid of Powell's BOBYQA and Levenberg-Marquardt.
    !
    ! Adapted by Patrick Macnamara
    ! https://sites.google.com/site/pmacnama/

    module dfbols
    use function_types
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: dp
    public :: bobyqa_h, bobyqa_h1

    contains

    !  Important Notice:
    !   These algorithms are modifications and based on the Software BOBYQA, authored by M. J. D. Powell,
    !   to minimize sum of squares with bound constraints by taking advantage of the problem structure.
    !   i.e. Min  F(x) := Sum_{i=1}^{mv}  v_err_i(x)^2, s.t. xl <= x <= xu, x \in R^n,
    !   where v_err(x) : R^n \to R^{mv} is a vector function.
    !   This subroutine seeks the least value of sum of the squres of the components of v_err(x)
    !   by combing trust region method and Levenberg-Marquardt method
    !
    !   References:
    !
    !   1.  M. J. D. Powell, The NEWUOA software for unconstrained optimization without derivatives,
    !       DAMTP 2004/ NA 05
    !   2.  M. J. D. Powell, The BOBYQA algorithm for bound constrained optimization without derivatives,
    !       DAMTP 2009/ NA 06
    !   3.  H. Zhang, A. R. CONN, AND K. SCHEINBERG, A derivative-free algorithm for the least-squares
    !       minimization, SIAM Journal on Optimization, 20 (2010), pp. 3555-3576.
    !   4.  H. Zhang, A. R. CONN, On the local convergence of a derivative-free algorithm for least-squares
    !       minimization,Computational Optimization and Applications, DOI 10.1007/s10589-010-9367-x
    !
    !      -----------------------------------------------------------------
    !      | This program is free software; you can redistribute it and/or  |
    !      |modify it under the terms of the GNU General Public License as  |
    !      |published by the Free Software Foundation; either version 2 of  |
    !      |the License, or (at your option) any later version.             |
    !      |This program is distributed in the hope that it will be useful, |
    !      |but WITHOUT ANY WARRANTY; without even the implied warranty of  |
    !      |MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the   |
    !      |GNU General Public License for more details.                    |
    !      |                                                                |
    !      |You should have received a copy of the GNU General Public       |
    !      |License along with this program; if not, write to the Free      |
    !      |Software Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, |
    !      |MA  02110-1301  USA                                             |
    !      -----------------------------------------------------------------|

    function bobyqa_h1 (fcn,n,mv,npt,x,xl,xu,fvec,rhobeg,rhoend,rhofac,iprint,maxfun,eflag,nf) result(f)
    class(multi_vfunctor), intent(in) :: fcn
    integer, intent(in) :: n,mv,npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(out), dimension(mv) :: fvec
    real(dp), intent(in) :: rhobeg, rhoend, rhofac
    integer, intent(in) :: iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    !
    !     N must be set to the number of variables and must be at least two.
    !     mv must be set to the lengh of the vector function v_err(x):  R^n \to R^{mv}.
    !     The maximum number variables in this codes: nmax =  100
    !     The maximum lengh of the vector function v_err(x): mmax = 400
    !     If n > 100 or m > 400, the parameter nmax and mmax need to be creased in
    !     subroutine  BOBYQB_H, PRELIM_H, RESCUE_H and TRSBOX_H
    !
    !     NPT is the number of interpolation conditions. Its value must be in the
    !     interval [N+2,2N+1].  Recommended: NPT = 2*N+1
    !
    !     Initial values of the variables must be set in X(1),X(2),...,X(N). They
    !     will be changed to the values that give the least calculated F= Sum_{i=1}^{mv} v_err_i(x)^2..
    !
    !     For I=1,2,...,N, XL(I) and XU(I) must provide the lower and upper
    !       bounds, respectively, on X(I). The construction of quadratic models
    !       requires XL(I) to be strictly less than XU(I) for each I. Further,
    !       the contribution to a model from changes to the I-th variable is
    !       damaged severely by rounding errors if XU(I)-XL(I) is too small.
    !
    !     RHOBEG and RHOEND must be set to the initial and final values of a trust
    !       region radius, so both must be positive with RHOEND no greater than
    !       RHOBEG. Typically, RHOBEG should be about one tenth of the greatest
    !       expected change to a variable, while RHOEND should indicate the
    !       accuracy that is required in the final values of the variables. An
    !       error return occurs if any of the differences XU(I)-XL(I), I=1,...,N,
    !       is less than 2*RHOBEG. Default: RHOBEG = 1.0, RHOEND = 10^{-8}
    !
    !     The value of IPRINT should be set to 0, 1, 2 or 3, which controls the
    !       amount of printing. Specifically, there is no output if IPRINT=0 and
    !       there is output only at the return if IPRINT=1. Otherwise, each new
    !       value of RHO is printed, with the best vector of variables so far and
    !       the corresponding value of the objective function. Further, each new
    !       value of F with its variables are output if IPRINT=3.
    !
    !     MAXFUN must be set to an upper bound on the number of calls of subroutine
    !     dfovec(n, mv, x, v_err) which provides the values of the vector function v_err(x).
    !     Here: n, mv, x \in R^n are input, v_err \in R^{mv} are output.
    !     Default:  MAXFUN= 400(n+1), i.e 400 (simplex) gradients for reasonable accuracy.
    !               MAXFUN= infinity, to let the algorithm explore the lowest function value
    !                       as much as it could.
    !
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
    !
    !     The array W will be used for working space (internally). Its length must be at least
    !       (NPT+5)*(NPT+N)+3*N*(N+5)/2.
    !
    !     SUBROUTINE dfovec(n, mv, x, v_err) must be provided by the user.
    !     It must provide the values of the vector function v_err(x) : R^n to R^{mv}
    !     at the variables X(1),X(2),...,X(N), which are generated automatically in
    !     a way that satisfies the bounds given in XL and XU.
    !
    !     Return if the value of NPT is unacceptable.
    !

    real(dp), dimension(:), allocatable, target :: w
    real(dp), dimension(:,:), pointer :: xpt, bmat, zmat
    real(dp) :: zero,temp
    integer :: nwork
    integer :: j,np,ndim
    integer :: ixb,ixp,ifv,ixo,igo,ihq,ipq,ibmat,izmat,isl,isu,ixn,ixa,id,ivl,iw
    integer :: ixb_,ixp_,ifv_,ixo_,igo_,ihq_,ipq_,ibmat_,izmat_,isl_,isu_,ixn_,ixa_,id_,ivl_,iw_
    integer :: jsl,jsu

    ! length of workspace array
    nwork = (npt+5)*(npt+n)+3*n*(n+5)/2

    ! initialize eflag = 1 (successful convergence)
    eflag = 1
    ! initialize number of function evaluations
    nf = 0
    ! initialize function value to -1.0
    f = -1.0d0

    np=n+1
    if (npt .lt. n+2 .or. npt .gt. 2*n+1) then
        PRINT '(/4X,"Return from BOBYQA_H because NPT is not in [N+2, 2N+1]")'
        eflag = -1
    else
        ! allocate memory for workspace array
        allocate( w(nwork) )

        !
        !     Partition the working space array, so that different parts of it can
        !     be treated separately during the calculation of BOBYQB. The partition
        !     requires the first (NPT+2)*(NPT+N)+3*N*(N+5)/2 elements of W plus the
        !     space that is taken by the last array in the argument list of BOBYQB.
        !
        ndim=npt+n

        ! Start Points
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

        ! End Points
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

        !
        !     Return if there is insufficient space between the bounds. Modify the
        !     initial X if necessary in order to avoid conflicts between the bounds
        !     and the construction of the first quadratic model. The lower and upper
        !     bounds on moves from the updated X are set now, in the ISL and ISU
        !     partitions of W, in order to provide useful and exact information about
        !     components of X that become within distance RHOBEG from their bounds.
        !
        zero=0.0d0
        do j=1,n
            temp=xu(j)-xl(j)
            if (temp .lt. rhobeg+rhobeg) then
                print '(/4X,"Return from BOBYQA_H because one of the differences XU(I)-XL(I)"/6X," is less than 2*RHOBEG.")'
                return
            end if
            jsl=isl+j-1
            jsu=jsl+n
            w(jsl)=xl(j)-x(j)
            w(jsu)=xu(j)-x(j)
            if (w(jsl) .ge. -rhobeg) then
                if (w(jsl) .ge. zero) then
                    x(j)=xl(j)
                    w(jsl)=zero
                    w(jsu)=temp
                else
                    x(j)=xl(j)+rhobeg
                    w(jsl)=-rhobeg
                    w(jsu)=dmax1(xu(j)-x(j),rhobeg)
                end if
            else if (w(jsu) .le. rhobeg) then
                if (w(jsu) .le. zero) then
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

        !
        !     Make the call of BOBYQB_H.
        !
        call bobyqb_h (fcn,n,npt,x,xl,xu,fvec,rhobeg,rhoend,rhofac,iprint,maxfun,eflag,nf,f,&
            w(ixb:ixb_),xpt,w(ifv:ifv_),w(ixo:ixo_),w(igo:igo_),w(ihq:ihq_),w(ipq:ipq_),bmat,zmat,&
            ndim,w(isl:isl_),w(isu:isu_),w(ixn:ixn_),w(ixa:ixa_),w(id:id_),w(ivl:ivl_),w(iw:iw_),mv)
    end if

    return

    end function bobyqa_h1

    !**************************************************************************
    ! easier to use version, set rhofac = 0.1 (the algorithm's default
    function bobyqa_h(fcn,n,mv,npt,x,xl,xu,fvec,rhobeg,rhoend,iprint,maxfun,eflag,nf) result(f)
    class(multi_vfunctor), intent(in) :: fcn
    integer, intent(in) :: n,mv,npt
    real(dp), intent(inout), dimension(n) :: x
    real(dp), intent(in), dimension(n) :: xl, xu
    real(dp), intent(out), dimension(mv) :: fvec
    real(dp), intent(in) :: rhobeg, rhoend
    integer, intent(in) :: iprint, maxfun
    integer, intent(out) :: eflag, nf
    real(dp) :: f ! output

    real(dp), parameter :: rhofac = 0.1_dp

    ! call bobyqa_h
    f = bobyqa_h1(fcn,n,mv,npt,x,xl,xu,fvec,rhobeg,rhoend,rhofac,iprint,maxfun,eflag,nf)

    end function bobyqa_h

    !**************************************************************************

    !
    !   Important Notice:
    !   This NEWUOB_H are modifications and based on the subroutine BOBYQB in the software
    !   BOBYQA, authored by M. J. D. Powell.
    !
    subroutine bobyqb_h (fcn,n,npt,x,xl,xu,v_err,rhobeg,rhoend,rhofac,iprint,&
        maxfun,eflag,nf,f,xbase,xpt,fval,xopt,gopt,hq,pq,bmat,zmat,ndim,&
        sl,su,xnew,xalt,d,vlag,w,mv)
    class(multi_vfunctor), intent(in) :: fcn
    integer, intent(in) :: n,npt,mv
    real(dp), intent(inout) :: x
    real(dp), intent(in) :: xl,xu
    real(dp), intent(out) :: v_err(:)
    real(dp), intent(in) :: rhobeg,rhoend,rhofac
    integer, intent(in) :: iprint,maxfun
    integer, intent(out) :: eflag,nf
    real(dp) :: f
    real(dp) :: xbase,xpt,fval,xopt,gopt,hq,pq,bmat,zmat
    integer, intent(in) :: ndim
    real(dp) :: sl,su,xnew,xalt,d,vlag
    real(dp), target :: w(:)

    dimension x(:),xl(:),xu(:),xbase(:),xpt(:,:),fval(:),&
        xopt(:),gopt(:),hq(:),pq(:),bmat(:,:),zmat(:,:),&
        sl(:),su(:),xnew(:),xalt(:),d(:),vlag(:)

    real(dp) :: half,one,ten,tenth,two,zero,hqv,gqv,pqv,fval_v,v_beg,fbeg,xoptsq,fsave
    real(dp) :: rho,delta,diffa,diffb,temp,t,dsq,crvmin,hd1,v_temp,vquad1,dnorm,distsq,errbig,diffc,frhosq,bdtol
    real(dp) :: bdtest,curv,fracsq,v_sumpq,sum,sumz,sumw,wv,v_vquad,v_diff,adelt,alpha,cauchy,suma,sumb,beta
    real(dp) :: bsum,dx,denom,delsq,scaden,biglsq,hdiag,den,fopt,diff,ratio,densav,pqvold,v_sum,gqsq,gisq,dist
    !integer :: nmax,mmax,nptmax
    integer :: np,nptm,nh,kopt,i,kbase,nresc,ntrits,m1,nfsav,ih,j,k,ip,jj,knew,jp,ksav
    integer :: nwork
    real(dp), dimension(:,:), pointer :: ptsaux

    !parameter (nmax = 100, mmax=400, nptmax=2*nmax+1)
    dimension gqv(mv,n),hqv(mv,(n+1)*n/2),&
        pqv(mv,npt), pqvold(mv),fval_v(mv,npt),v_sum(npt),&
        wv(mv,n), v_sumpq(mv), v_beg(mv), v_temp(mv),&
        v_diff(mv), v_vquad(mv),hd1(n)
    integer :: v_itest(mv)
    logical :: model_update, opt_update

    !if (n.gt.nmax) then
    !    print *, "in BOBYQB_H increase the dimension nmax to be at least", n
    !    STOP
    !endif
    !if (mv.gt.mmax) then
    !    print *, "in BOBYQB_H increase the dimension mmax to be at least", mv
    !    STOP
    !endif

    !
    !     Set some constants.
    !
    model_update = .true.
    opt_update = .true.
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
    !
    !     The call of PRELIM sets the elements of XBASE, XPT, FVAL, GOPT, HQ, PQ,
    !     BMAT and ZMAT for the first iteration, with the corresponding values of
    !     of NF and KOPT, which are the number of calls of CALFUN so far and the
    !     index of the interpolation point at the trust region centre. Then the
    !     initial XOPT is set too. The branch to label 720 occurs if MAXFUN is
    !     less than NPT. GOPT will be updated if KOPT is different from KBASE.
    !
    call prelim_h (fcn,n,npt,x,xl,xu,rhobeg,iprint,maxfun,xbase,xpt,&
        fval,hq,pq,bmat,zmat,ndim,sl,su,nf,kopt,&
        mv,hqv,gqv,pqv,fval_v,v_err,v_beg,fbeg)
    xoptsq=zero
    do 10 i=1,n
        xopt(i)=xpt(kopt,i)
10  xoptsq=xoptsq+xopt(i)**2
    fsave=fval(1)
    if (nf .lt. npt) then
        eflag = 0
        if (iprint .gt. 0) print 390
        goto 720
    end if
    kbase=1
    !
    !     Complete the settings that are required for the iterative procedure.
    !
    rho=rhobeg
    delta=rho
    nresc=nf
    ntrits=0
    diffa=zero
    diffb=zero
    do 15 m1=1,mv
15  v_itest(m1)=0
    nfsav=nf
    !
    !     Update GOPT if necessary before the first iteration and after each
    !     call of RESCUE that makes a call of CALFUN.
    !
20  if (kopt .ne. kbase) then
        model_update = .true.
        ih=0
        do 30 j=1,n
            do 30 i=1,j
                ih=ih+1
                if (i .lt. j) then
                    do 24 m1=1,mv
                        gqv(m1,j)=gqv(m1,j)+hqv(m1,ih)*xopt(i)
24                  continue
                endif
                do 26 m1=1,mv
                    gqv(m1,i)=gqv(m1,i)+hqv(m1,ih)*xopt(j)
26              continue
30      continue
        if (nf .gt. npt) then
            do 50 k=1,npt
                temp=zero
                do 40 j=1,n
40              temp=temp+xpt(k,j)*xopt(j)
                do 45 m1=1,mv
                    t=pqv(m1,k)*temp
                    do 45 i=1,n
45              gqv(m1,i)=gqv(m1,i)+t*xpt(k,i)
50          continue
        end if
    end if
    !
    !     Generate the next point in the trust region that provides a small value
    !     of the quadratic model subject to the constraints on the variables.
    !     The integer NTRITS is set to the number "trust region" iterations that
    !     have occurred since the last "alternative" iteration. If the length
    !     of XNEW-XOPT is less than HALF*RHO, however, then there is a branch to
    !     label 650 or 680 with NTRITS=-1, instead of calculating F at XNEW.
    !
60  call trsbox_h (n,npt,xpt,xopt,gopt,hq,sl,su,delta,xnew,d,&
        w(1:n),w(np:2*n),w(np+n:3*n),w(np+2*n:4*n),w(np+3*n:nwork),dsq,crvmin,&
        mv,hqv,gqv,pqv,fval_v,kopt,hd1,v_temp,vquad1,&
        model_update,opt_update)
    ! w(1:n),w(np:2*n),w(np+n:3*n), w(np+2*n:4*n),w(np+3*n:nwork)
    ! w,     w(np),    w(np+n),     w(np+2*n),    w(np+3*n),dsq,crvmin,&
    dnorm=dmin1(delta,dsqrt(dsq))
    if (dnorm .lt. half*rho) then
        ntrits=-1
        distsq=(ten*rho)**2
        if (nf .le. nfsav+2) goto 650
        !
        !     The following choice between labels 650 and 680 depends on whether or
        !     not our work with the current RHO seems to be complete. Either RHO is
        !     decreased or termination occurs if the errors in the quadratic model at
        !     the last three interpolation points compare favourably with predictions
        !     of likely improvements to the model within distance HALF*RHO of XOPT.
        !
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
                bdtest=bdtest+half*curv*rho
                if (bdtest .lt. bdtol) goto 650
            end if
80      continue
        goto 680
    end if
    ntrits=ntrits+1
    !
    !     Severe cancellation is likely to occur if XOPT is too far from XBASE.
    !     If the following test holds, then XBASE is shifted so that XOPT becomes
    !     zero. The appropriate changes are made to BMAT and to the second
    !     derivatives of the current model, beginning with the changes to BMAT
    !     that do not depend on ZMAT. VLAG is used temporarily for working space.
    !
    !   90 IF (DSQ .LE. 1.0D-3*XOPTSQ) THEN
90  if (dsq .le. 1.0d-1*xoptsq) then
        model_update = .true.
        fracsq=0.25d0*xoptsq
        do 95 m1=1,mv
95      v_sumpq(m1)=zero
        do 110 k=1,npt
            do 98 m1=1,mv
98          v_sumpq(m1)= v_sumpq(m1)+pqv(m1,k)
            sum=-half*xoptsq
            do 100 i=1,n
100         sum=sum+xpt(k,i)*xopt(i)
            w(npt+k)=sum
            temp=fracsq-half*sum
            do 110 i=1,n
                w(i)=bmat(k,i)
                vlag(i)=sum*xpt(k,i)+temp*xopt(i)
                ip=npt+i
                do 110 j=1,i
110     bmat(ip,j)=bmat(ip,j)+w(i)*vlag(j)+vlag(i)*w(j)
        !
        !     Then the revisions of BMAT that depend on ZMAT are calculated.
        !
        do 150 jj=1,nptm
            sumz=zero
            sumw=zero
            do 120 k=1,npt
                sumz=sumz+zmat(k,jj)
                vlag(k)=w(npt+k)*zmat(k,jj)
120         sumw=sumw+vlag(k)
            do 140 j=1,n
                sum=(fracsq*sumz-half*sumw)*xopt(j)
                do 130 k=1,npt
130             sum=sum+vlag(k)*xpt(k,j)
                w(j)=sum
                do 140 k=1,npt
140         bmat(k,j)=bmat(k,j)+sum*zmat(k,jj)
            do 150 i=1,n
                ip=i+npt
                temp=w(i)
                do 150 j=1,i
150     bmat(ip,j)=bmat(ip,j)+temp*w(j)
        !
        !     The following instructions complete the shift, including the changes
        !     to the second derivative parameters of the quadratic model.
        !
        ih=0
        do 170 j=1,n
            do 152 m1=1,mv
152         wv(m1,j)=-half*v_sumpq(m1)*xopt(j)
            do 160 k=1,npt
                do 154 m1=1,mv
154             wv(m1,j)=wv(m1,j)+pqv(m1,k)*xpt(k,j)
160         xpt(k,j)=xpt(k,j)-xopt(j)
            do 170 i=1,j
                ih=ih+1
                do 165 m1=1,mv
                    hqv(m1,ih)=hqv(m1,ih)+wv(m1,i)*xopt(j)+xopt(i)*wv(m1,j)
165             continue
170     bmat(npt+i,j)=bmat(npt+j,i)
        do 180 i=1,n
            xbase(i)=xbase(i)+xopt(i)
            xnew(i)=xnew(i)-xopt(i)
            sl(i)=sl(i)-xopt(i)
            su(i)=su(i)-xopt(i)
180     xopt(i)=zero
        xoptsq=zero
    end if
    if (ntrits .eq. 0) goto 210
    goto 230
    !
    !     XBASE is also moved to XOPT by a call of RESCUE. This calculation is
    !     more expensive than the previous shift, because new matrices BMAT and
    !     ZMAT are generated from scratch, which may include the replacement of
    !     interpolation points whose positions seem to be causing near linear
    !     dependence in the interpolation conditions. Therefore RESCUE is called
    !     only if rounding errors have reduced by at least a factor of two the
    !     denominator of the formula for updating the H matrix. It provides a
    !     useful safeguard, but is not invoked in most applications of BOBYQA.
    !
190 nfsav=nf
    kbase=kopt
    ptsaux(1:2,1:n) => w(1:2*n) ! reshape to pass as 2d array to rescue
    call rescue_h (fcn,n,npt,xl,xu,iprint,maxfun,xbase,xpt,fval,&
        xopt,hq,bmat,zmat,ndim,sl,su,nf,delta,kopt,&
        vlag,ptsaux,w(n+np:ndim+n),w(ndim+np:nwork),&
        mv,hqv,gqv,pqv,fval_v,wv,v_err,v_sumpq,v_vquad,v_diff,v_temp)

    !w(1:2*n),w(n+np:ndim+n),w(ndim+np:nwork)
    !w,       w(n+np),w(ndim+np),&
    !
    model_update = .true.

    !
    !     XOPT is updated now in case the branch below to label 720 is taken.
    !     Any updating of GOPT occurs after the branch below to label 20, which
    !     leads to a trust region iteration as does the branch to label 60.
    !
    xoptsq=zero
    if (kopt .ne. kbase) then
        do 200 i=1,n
            xopt(i)=xpt(kopt,i)
200     xoptsq=xoptsq+xopt(i)**2
    end if
    if (nf .lt. 0) then
        nf=maxfun
        eflag = 0
        if (iprint .gt. 0) print 390
        goto 720
    end if
    nresc=nf
    if (nfsav .lt. nf) then
        nfsav=nf
        goto 20
    end if
    if (ntrits .gt. 0) goto 60
    !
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
    !
210 continue

    call altmov (n,npt,xpt,xopt,bmat,zmat,ndim,sl,su,kopt,&
        knew,adelt,xnew,xalt,alpha,cauchy,w(1:n),w(np:ndim),w(ndim+1:nwork))
    !                                     w,     w(np),     w(ndim+1))
    do 220 i=1,n
220 d(i)=xnew(i)-xopt(i)
    !
    !     Calculate VLAG and BETA for the current choice of D. The scalar
    !     product of D with XPT(K,.) is going to be held in W(NPT+K) for
    !     use when VQUAD is calculated.
    !
230 do 250 k=1,npt
        suma=zero
        sumb=zero
        sum=zero
        do 240 j=1,n
            suma=suma+xpt(k,j)*d(j)
            sumb=sumb+xpt(k,j)*xopt(j)
240     sum=sum+bmat(k,j)*d(j)
        w(k)=suma*(half*suma+sumb)
        vlag(k)=sum
250 w(npt+k)=suma
    beta=zero
    do 270 jj=1,nptm
        sum=zero
        do 260 k=1,npt
260     sum=sum+zmat(k,jj)*w(k)
        beta=beta-sum*sum
        do 270 k=1,npt
270 vlag(k)=vlag(k)+sum*zmat(k,jj)
    dsq=zero
    bsum=zero
    dx=zero
    do 300 j=1,n
        dsq=dsq+d(j)**2
        sum=zero
        do 280 k=1,npt
280     sum=sum+w(k)*bmat(k,j)
        bsum=bsum+sum*d(j)
        jp=npt+j
        do 290 i=1,n
290     sum=sum+bmat(jp,i)*d(i)
        vlag(jp)=sum
        bsum=bsum+sum*d(j)
300 dx=dx+d(j)*xopt(j)
    beta=dx*dx+dsq*(xoptsq+dx+dx+half*dsq)+beta-bsum
    vlag(kopt)=vlag(kopt)+one
    !
    !     If NTRITS is zero, the denominator may be increased by replacing
    !     the step D of ALTMOV by a Cauchy step. Then RESCUE may be called if
    !     rounding errors have damaged the chosen denominator.
    !
    if (ntrits .eq. 0) then
        denom=vlag(knew)**2+alpha*beta
        if (denom .lt. cauchy .and. cauchy .gt. zero) then
            do 310 i=1,n
                xnew(i)=xalt(i)
310         d(i)=xnew(i)-xopt(i)
            cauchy=zero
            go to 230
        end if
        if (denom .le. half*vlag(knew)**2) then
            if (nf .gt. nresc) goto 190
            eflag = 2   ! too much cancellation in denominator
            if (iprint .gt. 0) print 320
320         format (/5X,'Return from BOBYQA_H because of much cancellation in a denominator.')
            goto 720
        end if
        !
        !     Alternatively, if NTRITS is positive, then set KNEW to the index of
        !     the next interpolation point to be deleted to make room for a trust
        !     region step. Again RESCUE may be called if rounding errors have damaged
        !     the chosen denominator, which is the reason for attempting to select
        !     KNEW before calculating the next value of the objective function.
        !
    else
        delsq=delta*delta
        scaden=zero
        biglsq=zero
        knew=0
        do 350 k=1,npt
            if (k .eq. kopt) goto 350
            hdiag=zero
            do 330 jj=1,nptm
330         hdiag=hdiag+zmat(k,jj)**2
            den=beta*hdiag+vlag(k)**2
            distsq=zero
            do 340 j=1,n
340         distsq=distsq+(xpt(k,j)-xopt(j))**2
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
            eflag = 2 ! too much cancellation in denominator
            if (iprint .gt. 0) print 320
            goto 720
        end iF
    END IF
    !
    !     Put the variables for the next calculation of the objective function
    !       in XNEW, with any adjustments for the bounds.
    !
    !
    !     Calculate the value of the objective function at XBASE+XNEW, unless
    !       the limit on the number of calculations of F has been reached.
    !
360 do 380 i=1,n
        x(i)=dmin1(dmax1(xl(i),xbase(i)+xnew(i)),xu(i))
        if (xnew(i) .eq. sl(i)) x(i)=xl(i)
        if (xnew(i) .eq. su(i)) x(i)=xu(i)
380 continue
    if (nf .ge. maxfun) then
        eflag = 0 ! maximum iterations
        if (iprint .gt. 0) print 390
390     format (/4X,'Return from BOBYQA_H because function has been called MAXFUN times.')
        goto 720
    end if
    nf=nf+1
!    IF (IPRINT .EQ. 3) THEN
!        PRINT 398, (X(I),I=1,N)
!398     FORMAT (/4X,'Before the call to function','    The corresponding X is:'/(2X,5D15.6))
!    END IF
    !
    !     dfovec(n, mv, x, v_err) provides the values of the vector function v_err(x): R^n \to R^{mv}.
    !     Here: n, mv, x \in R^n are input, v_err \in R^{mv} are output.
    !call dfovec(n, mv, x, v_err)
    call fcn%evaluate(x, v_err(1:mv))
    !
    !     f_value(mv,v_err,F) provides the value of the sum of the squres of the components of v_err(x)
    !     i.e. F = sum_{i=1}^{mv} v_err_i (x)^2
    call f_value(mv,v_err,F)
    !
    if (iprint .eq. 3) then
        print 400, nf,f,(x(i),i=1,n)
400     format (/4X,'Function number',I6,'    F =',1PD18.10,'    The corresponding X is:'/(2X,5D15.6))
    end if

    if(f.le.dmax1(1.d-12,1.d-20*fbeg)) then
        if (iprint > 0) print *, ""
        if (iprint > 0) print *, "   Return: F <= MAX(1.d-12,1.d-20*FBEG)"
        go to 720
    endif

    if (ntrits .eq. -1) then
        fsave=f
        goto 720
    end if
    !
    !     Use the quadratic model to predict the change in F due to the step D,
    !       and set DIFF to the error of this prediction.
    !
    !      VQUAD=ZERO
    do 405 m1=1,mv
405 v_vquad(m1)=zero
    ih=0
    do 410 j=1,n
        do 408 m1=1,mv
408     v_vquad(m1)=v_vquad(m1)+d(j)*gqv(m1,j)
        do 410 i=1,j
            ih=ih+1
            temp=d(i)*d(j)
            if (i .eq. j) temp=half*temp
            do 410 m1=1,mv
410 v_vquad(m1)=v_vquad(m1)+hqv(m1,ih)*temp
    do 420 k=1,npt
        do 420 m1=1,mv
420 v_vquad(m1)=v_vquad(m1)+half*pqv(m1,k)*w(npt+k)**2
    do 425 m1=1,mv
425 v_diff(m1)=v_err(m1)-fval_v(m1,kopt)-v_vquad(m1)
    if (ntrits .le. 0) then
        do 426 i=1,n
426     hd1(i) = zero
        ih=0
        do 427 j=1,n
            do 427 i=1,j
                ih=ih+1
                if (i .lt. j) hd1(j)=hd1(j)+hq(ih)*d(i)
427     hd1(i)=hd1(i)+hq(ih)*d(j)
        vquad1 = zero
        do 428 i=1,n
428     vquad1 = vquad1 + d(i)*(gopt(i)+half*hd1(i))
    endif
    fopt=fval(kopt)
    diff=f-fopt-vquad1
    diffc=diffb
    diffb=diffa
    diffa=dabs(diff)
    if (dnorm .gt. rho) nfsav=nf
    !
    !     Pick the next value of DELTA after a trust region step.
    !
    if (ntrits .gt. 0) then
        if (vquad1 .ge. zero) then
            eflag = 3 ! trust region step has failed to reduce q
            if (iprint .gt. 0) print 430
430         format (/4X,'Return from BOBYQA_H because a trust region step has failed to reduce Q.')
            goto 720
        end if
        ratio=(f-fopt)/vquad1
        if (ratio .le. tenth) then
            delta=dmin1(half*delta,dnorm)
        else if (ratio .le. 0.7d0) then
            delta=dmax1(half*delta,dnorm)
        else
            !              DELTA=DMAX1(HALF*DELTA,DNORM+DNORM)
            delta=dmin1(dmax1(2.d0*delta,4.d0*dnorm),1.d10)
        end if
        if (delta .le. 1.5d0*rho) delta=rho
        !
        !     Recalculate KNEW and DENOM if the new F is less than FOPT.
        !
        if (f .lt. fopt) then
            ksav=knew
            densav=denom
            delsq=delta*delta
            scaden=zero
            biglsq=zero
            knew=0
            do 460 k=1,npt
                hdiag=zero
                do 440 jj=1,nptm
440             hdiag=hdiag+zmat(k,jj)**2
                den=beta*hdiag+vlag(k)**2
                distsq=zero
                do 450 j=1,n
450             distsq=distsq+(xpt(k,j)-xnew(j))**2
                temp=dmax1(one,(distsq/delsq)**2)
                if (temp*den .gt. scaden) then
                    scaden=temp*den
                    knew=k
                    denom=den
                end if
460         biglsq=dmax1(biglsq,temp*vlag(k)**2)
            if (scaden .le. half*biglsq) then
                knew=ksav
                denom=densav
            end if
        end if
    end if
    !
    !     Update BMAT and ZMAT, so that the KNEW-th interpolation point can be
    !     moved. Also update the second derivative terms of the model.
    !
    call update (n,npt,bmat,zmat,ndim,vlag,beta,denom,knew,w)
    model_update = .true.
    ih=0
    do 465 m1=1,mv
        pqvold(m1) = pqv(m1,knew)
        pqv(m1,knew)=zero
465 continue
    do 470 i=1,n
        do 468 m1=1,mv
            v_temp(m1)=pqvold(m1)*xpt(knew,i)
468     continue
        do 470 j=1,i
            ih=ih+1
            do 470 m1=1,mv
                hqv(m1,ih)=hqv(m1,ih)+v_temp(m1)*xpt(knew,j)
470 continue
    do 480 jj=1,nptm
        do 475 m1=1,mv
            v_temp(m1)=v_diff(m1)*zmat(knew,jj)
475     continue
        do 480 k=1,npt
            do 480 m1=1,mv
                pqv(m1,k)=pqv(m1,k)+v_temp(m1)*zmat(k,jj)
480 continue
    !
    !     Include the new interpolation point, and make the changes to GOPT at
    !     the old XOPT that are caused by the updating of the quadratic model.
    !
    fval(knew)=f
    do 485 m1=1,mv
        fval_v(m1,knew)=v_err(m1)
485 continue
    do 490 i=1,n
        xpt(knew,i)=xnew(i)
490 w(i)=bmat(knew,i)
    do 520 k=1,npt
        suma=zero
        do 500 jj=1,nptm
500     suma=suma+zmat(knew,jj)*zmat(k,jj)
        sumb=zero
        do 510 j=1,n
510     sumb=sumb+xpt(k,j)*xopt(j)
        temp=suma*sumb
        do 520 i=1,n
520 w(i)=w(i)+temp*xpt(k,i)
    do 530 i=1,n
        do 530 m1=1,mv
            gqv(m1,i)=gqv(m1,i)+v_diff(m1)*w(i)
530 continue
    !
    !     Update XOPT, GOPT and KOPT if the new calculated F is less than FOPT.
    !
    if (f .lt. fopt) then
        opt_update = .true.
        model_update = .true.
        kopt=knew
        xoptsq=zero
        ih=0
        do 540 j=1,n
            xopt(j)=xnew(j)
            xoptsq=xoptsq+xopt(j)**2
            do 540 i=1,j
                ih=ih+1
                if (i .lt. j) then
                    do 535 m1=1,mv
535                 gqv(m1,j)=gqv(m1,j)+hqv(m1,ih)*d(i)
                endif
                do 540 m1=1,mv
                    gqv(m1,i)=gqv(m1,i)+hqv(m1,ih)*d(j)
540     continue
        do 560 k=1,npt
            temp=zero
            do 550 j=1,n
550         temp=temp+xpt(k,j)*d(j)
            do 555 m1=1,mv
555         v_temp(m1)=pqv(m1,k)*temp
            do 560 i=1,n
                do 560 m1=1,mv
                    gqv(m1,i)=gqv(m1,i)+v_temp(m1)*xpt(k,i)
560     continue
    end if
    !
    !     Calculate the parameters of the least Frobenius norm interpolant to
    !     the current data, the gradient of this interpolant at XOPT being put
    !     into VLAG(NPT+I), I=1,2,...,N.
    !
    if (ntrits .gt. 0) then
        do 568 k=1,npt
            t=zero
            do 565 j=1,n
565         t=t+xpt(k,j)*xopt(j)
568     v_sum(k) = t

        do 645 m1=1,mv
            do 570 k=1,npt
                vlag(k)=fval_v(m1,k)-fval_v(m1,kopt)
570         w(k)=zero
            do 590 j=1,nptm
                sum=zero
                do 580 k=1,npt
580             sum=sum+zmat(k,j)*vlag(k)
                do 590 k=1,npt
590         w(k)=w(k)+sum*zmat(k,j)
            do 610 k=1,npt
                w(k+npt)=w(k)
610         w(k)=v_sum(k)*w(k)
            gqsq=zero
            gisq=zero
            do 630 i=1,n
                sum=zero
                do 620 k=1,npt
620             sum=sum+bmat(k,i)*vlag(k)+xpt(k,i)*w(k)
                if (xopt(i) .eq. sl(i)) then
                    gqsq=gqsq+dmin1(zero,gqv(m1,i))**2
                    gisq=gisq+dmin1(zero,sum)**2
                else if (xopt(i) .eq. su(i)) then
                    gqsq=gqsq+dmax1(zero,gqv(m1,i))**2
                    gisq=gisq+dmax1(zero,sum)**2
                else
                    gqsq=gqsq+gqv(m1,i)**2
                    gisq=gisq+sum*sum
                end if
630         vlag(npt+i)=sum
            !
            !     Test whether to replace the new quadratic model by the least Frobenius
            !     norm interpolant, making the replacement if the test is satisfied.
            !
            v_itest(m1)=v_itest(m1)+1
            if (gqsq .lt. ten*gisq) v_itest(m1)=0
            if (v_itest(m1) .ge. 3) then
                model_update = .true.
                do 640 i=1,max0(npt,nh)
                    if (i .lt. n) gqv(m1,i)=vlag(npt+i)
                    if (i .le. npt) pqv(m1,i)=w(npt+i)
                    if (i .le. nh) hqv(m1,i)=zero
                    v_itest(m1)=0
640             continue
            endif
645     continue
    end if
    !
    !     If a trust region step has provided a sufficient decrease in F, then
    !     branch for another trust region calculation. The case NTRITS=0 occurs
    !     when the new interpolation point was reached by an alternative step.
    !
    if (ntrits .eq. 0) goto 60
    if (f .le. fopt+tenth*vquad1) goto 60
    !
    !     Alternatively, find out if the interpolation points are close enough
    !       to the best point so far.
    !
    distsq=dmax1((two*delta)**2,(ten*rho)**2)
650 knew=0
    do 670 k=1,npt
        sum=zero
        do 660 j=1,n
660     sum=sum+(xpt(k,j)-xopt(j))**2
        if (sum .gt. distsq) then
            knew=k
            distsq=sum
        end if
670 continue
    !
    !     If KNEW is positive, then ALTMOV finds alternative new positions for
    !     the KNEW-th interpolation point within distance ADELT of XOPT. It is
    !     reached via label 90. Otherwise, there is a branch to label 60 for
    !     another trust region iteration, unless the calculations with the
    !     current RHO are complete.
    !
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
    !
    !     The calculations with the current value of RHO are complete. Pick the
    !       next values of RHO and DELTA.
    !
680 if (rho .gt. rhoend) then
        delta=half*rho
        ratio=rho/rhoend
        if (ratio .le. 16.0d0) then
            rho=rhoend
        else if (ratio .le. 250.0d0) then
            rho=dsqrt(ratio)*rhoend
        else
            rho=rhofac*rho
        end if
        delta=dmax1(delta,rho)
        if (iprint .ge. 2) then
            if (iprint .ge. 3) print 690
690         format (5x)
            print 700, rho,nf
700         format (/4X,'New RHO =',1PD11.4,5X,'Number of', ' function values =',I6)
            print 710, fval(kopt),(xbase(i)+xopt(i),i=1,n)
710         format (4X,'Least value of F =',1PD23.15,9X,'The corresponding X is:'/(2X,5D15.6))
        end if
        ntrits=0
        nfsav=nf
        goto 60
    end if
    !
    !     Return from the calculation, after another Newton-Raphson step, if
    !       it is too short to have been tried before.
    !
    if (ntrits .eq. -1) goto 360
720 if (fval(kopt) .le. fsave) then
        do 730 i=1,n
            x(i)=dmin1(dmax1(xl(i),xbase(i)+xopt(i)),xu(i))
            if (xopt(i) .eq. sl(i)) x(i)=xl(i)
            if (xopt(i) .eq. su(i)) x(i)=xu(i)
730     continue
        f=fval(kopt)
        do 735 m1=1,mv
735     v_err(m1)=fval_v(m1,kopt)
    end if
    if (iprint .ge. 1) then
        print 740, nf
740     format (/4X,'At the return from BOBYQA_H',5X,'Number of function values =',I6)
        print 710, f,(x(i),i=1,n)
    end if
    return
    end subroutine bobyqb_h

    !**************************************************************************

    subroutine altmov (n,npt,xpt,xopt,bmat,zmat,ndim,sl,su,kopt,&
        knew,adelt,xnew,xalt,alpha,cauchy,glag,hcol,w)
    integer, intent(in) :: n,npt
    real(dp) :: xpt,xopt,bmat,zmat
    integer, intent(in) :: ndim
    real(dp) :: sl,su
    integer :: kopt,knew
    real(dp) :: adelt,xnew,xalt,alpha,cauchy,glag,hcol,w

    dimension xpt(:,:),xopt(:),bmat(:,:),zmat(:,:),sl(:),&
        su(:),xnew(:),xalt(:),glag(:),hcol(:),w(:)
    !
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

    real(dp) :: half,one,zero,const,temp,ha,presav,dderiv,distsq,subd,slbd,sumin,diff,step,vlag
    real(dp) :: tempd,tempa,tempb,predsq,stpsav,bigstp,wfixsq,ggfree,wsqsav,gw,curv,scale,csave
    integer :: k,j,i,ilbd,iubd,isbd,ksav,ibdsav,iflag

    !
    !     Set the first NPT components of W to the leading elements of the
    !     KNEW-th column of the H matrix.
    !
    HALF=0.5D0
    ONE=1.0D0
    ZERO=0.0D0
    CONST=ONE+DSQRT(2.0D0)
    DO 10 K=1,NPT
10  HCOL(K)=ZERO
    DO 20 J=1,NPT-N-1
        TEMP=ZMAT(KNEW,J)
        DO 20 K=1,NPT
20  HCOL(K)=HCOL(K)+TEMP*ZMAT(K,J)
    ALPHA=HCOL(KNEW)
    HA=HALF*ALPHA
    !
    !     Calculate the gradient of the KNEW-th Lagrange function at XOPT.
    !
    DO 30 I=1,N
30  GLAG(I)=BMAT(KNEW,I)
    DO 50 K=1,NPT
        TEMP=ZERO
        DO 40 J=1,N
40      TEMP=TEMP+XPT(K,J)*XOPT(J)
        TEMP=HCOL(K)*TEMP
        DO 50 I=1,N
50  GLAG(I)=GLAG(I)+TEMP*XPT(K,I)
    !
    !     Search for a large denominator along the straight lines through XOPT
    !     and another interpolation point. SLBD and SUBD will be lower and upper
    !     bounds on the step along each of these lines in turn. PREDSQ will be
    !     set to the square of the predicted denominator for each line. PRESAV
    !     will be set to the largest admissible value of PREDSQ that occurs.
    !
    PRESAV=ZERO
    DO 80 K=1,NPT
        IF (K .EQ. KOPT) GOTO 80
        DDERIV=ZERO
        DISTSQ=ZERO
        DO 60 I=1,N
            TEMP=XPT(K,I)-XOPT(I)
            DDERIV=DDERIV+GLAG(I)*TEMP
60      DISTSQ=DISTSQ+TEMP*TEMP
        SUBD=ADELT/DSQRT(DISTSQ)
        SLBD=-SUBD
        ILBD=0
        IUBD=0
        SUMIN=DMIN1(ONE,SUBD)
        !
        !     Revise SLBD and SUBD if necessary because of the bounds in SL and SU.
        !
        DO 70 I=1,N
            TEMP=XPT(K,I)-XOPT(I)
            IF (TEMP .GT. ZERO) THEN
                IF (SLBD*TEMP .LT. SL(I)-XOPT(I)) THEN
                    SLBD=(SL(I)-XOPT(I))/TEMP
                    ILBD=-I
                END IF
                IF (SUBD*TEMP .GT. SU(I)-XOPT(I)) THEN
                    SUBD=DMAX1(SUMIN,(SU(I)-XOPT(I))/TEMP)
                    IUBD=I
                END IF
            ELSE IF (TEMP .LT. ZERO) THEN
                IF (SLBD*TEMP .GT. SU(I)-XOPT(I)) THEN
                    SLBD=(SU(I)-XOPT(I))/TEMP
                    ILBD=I
                END IF
                IF (SUBD*TEMP .LT. SL(I)-XOPT(I)) THEN
                    SUBD=DMAX1(SUMIN,(SL(I)-XOPT(I))/TEMP)
                    IUBD=-I
                END IF
            END IF
70      CONTINUE
        !
        !     Seek a large modulus of the KNEW-th Lagrange function when the index
        !     of the other interpolation point on the line through XOPT is KNEW.
        !
        IF (K .EQ. KNEW) THEN
            DIFF=DDERIV-ONE
            STEP=SLBD
            VLAG=SLBD*(DDERIV-SLBD*DIFF)
            ISBD=ILBD
            TEMP=SUBD*(DDERIV-SUBD*DIFF)
            IF (DABS(TEMP) .GT. DABS(VLAG)) THEN
                STEP=SUBD
                VLAG=TEMP
                ISBD=IUBD
            END IF
            TEMPD=HALF*DDERIV
            TEMPA=TEMPD-DIFF*SLBD
            TEMPB=TEMPD-DIFF*SUBD
            IF (TEMPA*TEMPB .LT. ZERO) THEN
                TEMP=TEMPD*TEMPD/DIFF
                IF (DABS(TEMP) .GT. DABS(VLAG)) THEN
                    STEP=TEMPD/DIFF
                    VLAG=TEMP
                    ISBD=0
                END IF
            END IF
            !
            !     Search along each of the other lines through XOPT and another point.
            !
        ELSE
            STEP=SLBD
            VLAG=SLBD*(ONE-SLBD)
            ISBD=ILBD
            TEMP=SUBD*(ONE-SUBD)
            IF (DABS(TEMP) .GT. DABS(VLAG)) THEN
                STEP=SUBD
                VLAG=TEMP
                ISBD=IUBD
            END IF
            IF (SUBD .GT. HALF) THEN
                IF (DABS(VLAG) .LT. 0.25D0) THEN
                    STEP=HALF
                    VLAG=0.25D0
                    ISBD=0
                END IF
            END IF
            VLAG=VLAG*DDERIV
        END IF
        !
        !     Calculate PREDSQ for the current line search and maintain PRESAV.
        !
        TEMP=STEP*(ONE-STEP)*DISTSQ
        PREDSQ=VLAG*VLAG*(VLAG*VLAG+HA*TEMP*TEMP)
        IF (PREDSQ .GT. PRESAV) THEN
            PRESAV=PREDSQ
            KSAV=K
            STPSAV=STEP
            IBDSAV=ISBD
        END IF
80  CONTINUE
    !
    !     Construct XNEW in a way that satisfies the bound constraints exactly.
    !
    DO 90 I=1,N
        TEMP=XOPT(I)+STPSAV*(XPT(KSAV,I)-XOPT(I))
90  XNEW(I)=DMAX1(SL(I),DMIN1(SU(I),TEMP))
    IF (IBDSAV .LT. 0) XNEW(-IBDSAV)=SL(-IBDSAV)
    IF (IBDSAV .GT. 0) XNEW(IBDSAV)=SU(IBDSAV)
    !
    !     Prepare for the iterative method that assembles the constrained Cauchy
    !     step in W. The sum of squares of the fixed components of W is formed in
    !     WFIXSQ, and the free components of W are set to BIGSTP.
    !
    BIGSTP=ADELT+ADELT
    IFLAG=0
100 WFIXSQ=ZERO
    GGFREE=ZERO
    DO 110 I=1,N
        W(I)=ZERO
        TEMPA=DMIN1(XOPT(I)-SL(I),GLAG(I))
        TEMPB=DMAX1(XOPT(I)-SU(I),GLAG(I))
        IF (TEMPA .GT. ZERO .OR. TEMPB .LT. ZERO) THEN
            W(I)=BIGSTP
            GGFREE=GGFREE+GLAG(I)**2
        END IF
110 CONTINUE
    IF (GGFREE .EQ. ZERO) THEN
        CAUCHY=ZERO
        GOTO 200
    END IF
    !
    !     Investigate whether more components of W can be fixed.
    !
120 TEMP=ADELT*ADELT-WFIXSQ
    IF (TEMP .GT. ZERO) THEN
        WSQSAV=WFIXSQ
        STEP=DSQRT(TEMP/GGFREE)
        GGFREE=ZERO
        DO 130 I=1,N
            IF (W(I) .EQ. BIGSTP) THEN
                TEMP=XOPT(I)-STEP*GLAG(I)
                IF (TEMP .LE. SL(I)) THEN
                    W(I)=SL(I)-XOPT(I)
                    WFIXSQ=WFIXSQ+W(I)**2
                ELSE IF (TEMP .GE. SU(I)) THEN
                    W(I)=SU(I)-XOPT(I)
                    WFIXSQ=WFIXSQ+W(I)**2
                ELSE
                    GGFREE=GGFREE+GLAG(I)**2
                END IF
            END IF
130     CONTINUE
        IF (WFIXSQ .GT. WSQSAV .AND. GGFREE .GT. ZERO) GOTO 120
    END IF
    !
    !     Set the remaining free components of W and all components of XALT,
    !     except that W may be scaled later.
    !
    GW=ZERO
    DO 140 I=1,N
        IF (W(I) .EQ. BIGSTP) THEN
            W(I)=-STEP*GLAG(I)
            XALT(I)=DMAX1(SL(I),DMIN1(SU(I),XOPT(I)+W(I)))
        ELSE IF (W(I) .EQ. ZERO) THEN
            XALT(I)=XOPT(I)
        ELSE IF (GLAG(I) .GT. ZERO) THEN
            XALT(I)=SL(I)
        ELSE
            XALT(I)=SU(I)
        END IF
140 GW=GW+GLAG(I)*W(I)
    !
    !     Set CURV to the curvature of the KNEW-th Lagrange function along W.
    !     Scale W by a factor less than one if that can reduce the modulus of
    !     the Lagrange function at XOPT+W. Set CAUCHY to the final value of
    !     the square of this function.
    !
    CURV=ZERO
    DO 160 K=1,NPT
        TEMP=ZERO
        DO 150 J=1,N
150     TEMP=TEMP+XPT(K,J)*W(J)
160 CURV=CURV+HCOL(K)*TEMP*TEMP
    IF (IFLAG .EQ. 1) CURV=-CURV
    IF (CURV .GT. -GW .AND. CURV .LT. -CONST*GW) THEN
        SCALE=-GW/CURV
        DO 170 I=1,N
            TEMP=XOPT(I)+SCALE*W(I)
170     XALT(I)=DMAX1(SL(I),DMIN1(SU(I),TEMP))
        CAUCHY=(HALF*GW*SCALE)**2
    ELSE
        CAUCHY=(GW+HALF*CURV)**2
    END IF
    !
    !     If IFLAG is zero, then XALT is calculated as before after reversing
    !     the sign of GLAG. Thus two XALT vectors become available. The one that
    !     is chosen is the one that gives the larger value of CAUCHY.
    !
    IF (IFLAG .EQ. 0) THEN
        DO 180 I=1,N
            GLAG(I)=-GLAG(I)
180     W(N+I)=XALT(I)
        CSAVE=CAUCHY
        IFLAG=1
        GOTO 100
    END IF
    IF (CSAVE .GT. CAUCHY) THEN
        DO 190 I=1,N
190     XALT(I)=W(N+I)
        CAUCHY=CSAVE
    END IF
200 RETURN
    end subroutine altmov

    !**************************************************************************

    !
    !   Important Notice:
    !   This PRELIM_H are modifications and based on the subroutine PRELIM in the software
    !   BOBYQA, authored by M. J. D. Powell.
    !
    subroutine prelim_h (fcn,n,npt,x,xl,xu,rhobeg,iprint,maxfun,xbase,&
        xpt,fval,hq,pq,bmat,zmat,ndim,sl,su,nf,kopt,&
        mv,hqv,gqv,pqv,fval_v,v_err,v_beg,fbeg)
    class(multi_vfunctor), intent(in) :: fcn
    integer, intent(in) :: n,npt
    real(dp) :: x,xl,xu
    real(dp) :: rhobeg
    integer, intent(in) :: iprint,maxfun
    real(dp) :: xbase,xpt,fval,hq,pq,bmat,zmat
    integer, intent(in) :: ndim
    real(dp) :: sl,su
    integer :: nf,kopt
    integer, intent(in) :: mv
    real(dp) :: hqv,gqv,pqv,fval_v,v_err,v_beg,fbeg

    real(dp) :: half,one,two,zero,rhosq,recip,stepa,stepb,f,diff,temp
    !integer :: nmax,mmax
    integer :: np,j,k,i,ih,m1,nfm,nfx

    !parameter (nmax = 100, mmax=400)
    dimension x(:),xl(:),xu(:),xbase(:),xpt(:,:),fval(:),&
        hq(:),pq(:),bmat(:,:),zmat(:,:),sl(:),su(:)
    dimension hqv(:,:),gqv(:,:),pqv(:,:),fval_v(:,:)
    dimension v_err(:),v_beg(:)
    !dimension hqv(mv,*),gqv(mv,*),pqv(mv,*),fval_v(mv,*)
    !dimension v_err(:),v_beg(*)

    !
    !     Set some constants.
    !
    HALF=0.5D0
    ONE=1.0D0
    TWO=2.0D0
    ZERO=0.0D0
    RHOSQ=RHOBEG*RHOBEG
    RECIP=ONE/RHOSQ
    NP=N+1
    !
    !     Set XBASE to the initial vector of variables, and set the initial
    !     elements of XPT, BMAT, HQ, PQ and ZMAT to zero.
    !
    DO 20 J=1,N
        XBASE(J)=X(J)
        DO 10 K=1,NPT
10      XPT(K,J)=ZERO
        DO 20 I=1,NDIM
20  BMAT(I,J)=ZERO
    DO 30 IH=1,(N*NP)/2
        do 25 m1=1, mv
25      HQV(m1,IH)=zero
30  HQ(IH)=ZERO
    DO 40 K=1,NPT
        do 35 m1=1, mv
35      PQV(m1,K)=zero
        PQ(K)=ZERO
        DO 40 J=1,NPT-NP
40  ZMAT(K,J)=ZERO
    !
    !     Begin the initialization procedure. NF becomes one more than the number
    !     of function values so far. The coordinates of the displacement of the
    !     next initial interpolation point from XBASE are set in XPT(NF+1,.).
    !
    NF=0
50  NFM=NF
    NFX=NF-N
    NF=NF+1
    IF (NFM .LE. 2*N) THEN
        IF (NFM .GE. 1 .AND. NFM .LE. N) THEN
            STEPA=RHOBEG
            IF (SU(NFM) .EQ. ZERO) STEPA=-STEPA
            XPT(NF,NFM)=STEPA
        ELSE IF (NFM .GT. N) THEN
            STEPA=XPT(NF-N,NFX)
            STEPB=-RHOBEG
            IF (SL(NFX) .EQ. ZERO) STEPB=DMIN1(TWO*RHOBEG,SU(NFX))
            IF (SU(NFX) .EQ. ZERO) STEPB=DMAX1(-TWO*RHOBEG,SL(NFX))
            XPT(NF,NFX)=STEPB
        END IF
    END IF
    !
    !     Calculate the next value of F. The least function value so far and
    !     its index are required.
    !
    DO 60 J=1,N
        X(J)=DMIN1(DMAX1(XL(J),XBASE(J)+XPT(NF,J)),XU(J))
        IF (XPT(NF,J) .EQ. SL(J)) X(J)=XL(J)
        IF (XPT(NF,J) .EQ. SU(J)) X(J)=XU(J)
60  CONTINUE
    !
    !     dfovec(n, mv, x, v_err) provides the values of the vector function v_err(x): R^n \to R^{mv}.
    !     Here: n, mv, x \in R^n are input, v_err \in R^{mv} are output.
    !call dfovec(n, mv, x, v_err)
    call fcn%evaluate(x, v_err(1:mv))
    !
    !     f_value(mv,v_err,F) provides the value of the sum of the squres of the components of v_err(x)
    !     i.e. F = sum_{i=1}^{mv} v_err_i (x)^2
    call f_value(mv,v_err(1:mv),F)
    !
    IF (IPRINT .EQ. 3) THEN
        PRINT 70, NF,F,(X(I),I=1,N)
70      FORMAT (/4X,'Function number',I6,'    F =',1PD18.10,'    The corresponding X is:'/(2X,5D15.6))
    END IF
    FVAL(NF)=F
    do 72 m1=1,mv
72  FVAL_V(m1,NF)=v_err(m1)
    IF (NF .EQ. 1) THEN
        FBEG=F
        KOPT=1
        do 75 m1=1,mv
75      v_beg(m1) = v_err(m1)
    ELSE IF (F .LT. FVAL(KOPT)) THEN
        KOPT=NF
    END IF
    !
    !     Set the nonzero initial elements of BMAT and the quadratic model in the
    !     cases when NF is at most 2*N+1.
    !
    IF (NF .LE. 2*N+1) THEN
        IF (NF .GE. 2 .AND. NF .LE. N+1) THEN
            do 78 m1=1,mv
78          GQV(m1,NFM)=(v_err(m1)-v_beg(m1))/STEPA
            IF (NPT .LT. NF+N) THEN
                BMAT(1,NFM)=-ONE/STEPA
                BMAT(NF,NFM)=ONE/STEPA
                BMAT(NPT+NFM,NFM)=-HALF*RHOSQ
            END IF
        ELSE IF (NF .GE. N+2) THEN
            IH=(NFX*(NFX+1))/2
            DIFF=STEPB-STEPA
            do 79 m1=1, mv
                TEMP=(v_err(m1)-v_beg(m1))/STEPB
                HQV(m1,IH)=TWO*(TEMP-GQV(m1,NFX))/DIFF
                GQV(m1,NFX)=(GQV(m1,NFX)*STEPB-TEMP*STEPA)/DIFF
79          continue
            IF (STEPA*STEPB .LT. ZERO) THEN
                IF (F .LT. FVAL(NF-N)) THEN
                    FVAL(NF)=FVAL(NF-N)
                    FVAL(NF-N)=F
                    do 80 m1=1, mv
                        FVAL_V(m1,NF)=FVAL_V(m1,NF-N)
                        FVAL_V(m1,NF-N)=v_err(m1)
80                  continue
                    IF (KOPT .EQ. NF) KOPT=NF-N
                    XPT(NF-N,NFX)=STEPB
                    XPT(NF,NFX)=STEPA
                END IF
            END IF
            BMAT(1,NFX)=-(STEPA+STEPB)/(STEPA*STEPB)
            BMAT(NF,NFX)=-HALF/XPT(NF-N,NFX)
            BMAT(NF-N,NFX)=-BMAT(1,NFX)-BMAT(NF,NFX)
            ZMAT(1,NFX)=DSQRT(TWO)/(STEPA*STEPB)
            ZMAT(NF,NFX)=DSQRT(HALF)/RHOSQ
            ZMAT(NF-N,NFX)=-ZMAT(1,NFX)-ZMAT(NF,NFX)
        END IF
    END IF
    IF (NF .LT. NPT .AND. NF .LT. MAXFUN) GOTO 50
    RETURN
    end subroutine prelim_h

    !**************************************************************************

    !
    !   Important Notice:
    !   This RESCUE_H are modifications and based on the subroutine RESCUE in the software
    !   BOBYQA, authored by M. J. D. Powell.
    !
    subroutine rescue_h (fcn,n,npt,xl,xu,iprint,maxfun,xbase,xpt,&
        fval,xopt,hq,bmat,zmat,ndim,sl,su,nf,delta,&
        kopt,vlag,ptsaux,ptsid,w,&
        mv,hqv,gqv,pqv,fval_v,wv,v_err,v_sumpq,v_vquad,v_diff,v_temp)
    class(multi_vfunctor), intent(in) :: fcn
    integer, intent(in) :: n,npt
    real(dp) :: xl,xu
    integer, intent(in) :: iprint,maxfun
    real(dp) :: xbase,xpt,fval,xopt,hq,bmat,zmat
    integer, intent(in) :: ndim
    real(dp) :: sl,su
    integer :: nf
    real(dp) :: delta
    integer :: kopt
    real(dp) :: vlag,ptsaux,ptsid,w
    integer, intent(in) :: mv
    real(dp) :: hqv,gqv,pqv,fval_v,wv,v_err,v_sumpq,v_vquad,v_diff,v_temp

    real(dp) :: half,one,zero,sfrac,winc,distsq,temp,fbase
    real(dp) :: v_fbase,beta,denom,dsqmin,sum,bsum,vlmxsq,hdiag,den,xp,xq,f
    integer :: np,nptm,m1,k,j,ih,i,jp,jpn,iw,ip,iq,nrem,kold,knew,kpt,ihp,ihq
    !integer :: nmax, mmax, nptmax
    !parameter (nmax = 100, mmax=400, nptmax=2*nmax+1)
    dimension xl(:),xu(:),xbase(:),xpt(:,:),fval(:),xopt(:),&
        hq(:),bmat(:,:),zmat(:,:),sl(:),su(:),&
        vlag(:),ptsaux(:,:),ptsid(:),w(:)
    dimension hqv(:,:),gqv(:,:),pqv(:,:),fval_v(:,:),&
        wv(:,:),v_err(:),v_sumpq(:),v_vquad(:),v_diff(:),v_temp(:)
    !dimension xl(:),xu(:),xbase(:),xpt(:,:),fval(:),xopt(:),&
    !    hq(:),bmat(:,:),zmat(:,:),sl(:),su(:),&
    !    vlag(:),ptsaux(2,*),ptsid(*),w(*)
    !dimension HQV(mv,*),GQV(mv,*),PQV(mv,*),FVAL_V(mv,*),&
    !    WV(mv,*),v_err(:),v_sumpq(*),v_vquad(*),v_diff(*),v_temp(*)
    dimension v_fbase(mv)

    !
    !     Set some constants.
    !
    HALF=0.5D0
    ONE=1.0D0
    ZERO=0.0D0
    NP=N+1
    SFRAC=HALF/DFLOAT(NP)
    NPTM=NPT-NP
    !
    !     Shift the interpolation points so that XOPT becomes the origin, and set
    !     the elements of ZMAT to zero. The value of SUMPQ is required in the
    !     updating of HQ below. The squares of the distances from XOPT to the
    !     other interpolation points are set at the end of W. Increments of WINC
    !     may be added later to these squares to balance the consideration of
    !     the choice of point that is going to become current.
    !
    !      SUMPQ=ZERO
    do 5 m1=1,mv
5   v_sumpq(m1)=ZERO
    WINC=ZERO
    DO 20 K=1,NPT
        DISTSQ=ZERO
        DO 10 J=1,N
            XPT(K,J)=XPT(K,J)-XOPT(J)
10      DISTSQ=DISTSQ+XPT(K,J)**2
        do 15 m1=1,mv
15      v_sumpq(m1)= v_sumpq(m1)+PQV(m1,k)
        W(NDIM+K)=DISTSQ
        WINC=DMAX1(WINC,DISTSQ)
        DO 20 J=1,NPTM
20  ZMAT(K,J)=ZERO
    !
    !     Update HQ so that HQ and PQ define the second derivatives of the model
    !     after XBASE has been shifted to the trust region centre.
    !
    IH=0
    DO 40 J=1,N
        do 25 m1=1,mv
25      WV(m1,J)=HALF*v_sumpq(m1)*XOPT(J)
        DO 30 K=1,NPT
            do 30 m1=1,mv
30      WV(m1,J)=WV(m1,J)+PQV(m1,K)*XPT(K,J)
        DO 40 I=1,J
            IH=IH+1
            do 40 m1=1,mv
                HQV(m1,IH)=HQV(m1,IH)+WV(m1,I)*XOPT(J)+WV(m1,J)*XOPT(I)
40  continue
    !
    !     Shift XBASE, SL, SU and XOPT. Set the elements of BMAT to zero, and
    !     also set the elements of PTSAUX.
    !
    DO 50 J=1,N
        XBASE(J)=XBASE(J)+XOPT(J)
        SL(J)=SL(J)-XOPT(J)
        SU(J)=SU(J)-XOPT(J)
        XOPT(J)=ZERO
        PTSAUX(1,J)=DMIN1(DELTA,SU(J))
        PTSAUX(2,J)=DMAX1(-DELTA,SL(J))
        IF (PTSAUX(1,J)+PTSAUX(2,J) .LT. ZERO) THEN
            TEMP=PTSAUX(1,J)
            PTSAUX(1,J)=PTSAUX(2,J)
            PTSAUX(2,J)=TEMP
        END IF
        IF (DABS(PTSAUX(2,J)) .LT. HALF*DABS(PTSAUX(1,J))) THEN
            PTSAUX(2,J)=HALF*PTSAUX(1,J)
        END IF
        DO 50 I=1,NDIM
50  BMAT(I,J)=ZERO
    FBASE=FVAL(KOPT)
    do 55 m1=1,mv
55  v_fbase(m1)=FVAL_V(m1,KOPT)
    !
    !     Set the identifiers of the artificial interpolation points that are
    !     along a coordinate direction from XOPT, and set the corresponding
    !     nonzero elements of BMAT and ZMAT.
    !
    PTSID(1)=SFRAC
    DO 60 J=1,N
        JP=J+1
        JPN=JP+N
        PTSID(JP)=DFLOAT(J)+SFRAC
        IF (JPN .LE. NPT) THEN
            PTSID(JPN)=DFLOAT(J)/DFLOAT(NP)+SFRAC
            TEMP=ONE/(PTSAUX(1,J)-PTSAUX(2,J))
            BMAT(JP,J)=-TEMP+ONE/PTSAUX(1,J)
            BMAT(JPN,J)=TEMP+ONE/PTSAUX(2,J)
            BMAT(1,J)=-BMAT(JP,J)-BMAT(JPN,J)
            ZMAT(1,J)=DSQRT(2.0D0)/DABS(PTSAUX(1,J)*PTSAUX(2,J))
            ZMAT(JP,J)=ZMAT(1,J)*PTSAUX(2,J)*TEMP
            ZMAT(JPN,J)=-ZMAT(1,J)*PTSAUX(1,J)*TEMP
        ELSE
            BMAT(1,J)=-ONE/PTSAUX(1,J)
            BMAT(JP,J)=ONE/PTSAUX(1,J)
            BMAT(J+NPT,J)=-HALF*PTSAUX(1,J)**2
        END IF
60  CONTINUE
    !
    !     Set any remaining identifiers with their nonzero elements of ZMAT.
    !
    IF (NPT .GE. N+NP) THEN
        DO 70 K=2*NP,NPT
            IW=(DFLOAT(K-NP)-HALF)/DFLOAT(N)
            IP=K-NP-IW*N
            IQ=IP+IW
            IF (IQ .GT. N) IQ=IQ-N
            PTSID(K)=DFLOAT(IP)+DFLOAT(IQ)/DFLOAT(NP)+SFRAC
            TEMP=ONE/(PTSAUX(1,IP)*PTSAUX(1,IQ))
            ZMAT(1,K-NP)=TEMP
            ZMAT(IP+1,K-NP)=-TEMP
            ZMAT(IQ+1,K-NP)=-TEMP
70      ZMAT(K,K-NP)=TEMP
    END IF
    NREM=NPT
    KOLD=1
    KNEW=KOPT
    !
    !     Reorder the provisional points in the way that exchanges PTSID(KOLD)
    !     with PTSID(KNEW).
    !
80  DO 90 J=1,N
        TEMP=BMAT(KOLD,J)
        BMAT(KOLD,J)=BMAT(KNEW,J)
90  BMAT(KNEW,J)=TEMP
    DO 100 J=1,NPTM
        TEMP=ZMAT(KOLD,J)
        ZMAT(KOLD,J)=ZMAT(KNEW,J)
100 ZMAT(KNEW,J)=TEMP
    PTSID(KOLD)=PTSID(KNEW)
    PTSID(KNEW)=ZERO
    W(NDIM+KNEW)=ZERO
    NREM=NREM-1
    IF (KNEW .NE. KOPT) THEN
        TEMP=VLAG(KOLD)
        VLAG(KOLD)=VLAG(KNEW)
        VLAG(KNEW)=TEMP
        !
        !     Update the BMAT and ZMAT matrices so that the status of the KNEW-th
        !     interpolation point can be changed from provisional to original. The
        !     branch to label 350 occurs if all the original points are reinstated.
        !     The nonnegative values of W(NDIM+K) are required in the search below.
        !
        CALL UPDATE (N,NPT,BMAT,ZMAT,NDIM,VLAG,BETA,DENOM,KNEW,W)
        IF (NREM .EQ. 0) GOTO 350
        DO 110 K=1,NPT
110     W(NDIM+K)=DABS(W(NDIM+K))
    END IF
    !
    !     Pick the index KNEW of an original interpolation point that has not
    !     yet replaced one of the provisional interpolation points, giving
    !     attention to the closeness to XOPT and to previous tries with KNEW.
    !
120 DSQMIN=ZERO
    DO 130 K=1,NPT
        IF (W(NDIM+K) .GT. ZERO) THEN
            IF (DSQMIN .EQ. ZERO .OR. W(NDIM+K) .LT. DSQMIN) THEN
                KNEW=K
                DSQMIN=W(NDIM+K)
            END IF
        END IF
130 CONTINUE
    IF (DSQMIN .EQ. ZERO) GOTO 260
    !
    !     Form the W-vector of the chosen original interpolation point.
    !
    DO 140 J=1,N
140 W(NPT+J)=XPT(KNEW,J)
    DO 160 K=1,NPT
        SUM=ZERO
        IF (K .EQ. KOPT) THEN
            CONTINUE
        ELSE IF (PTSID(K) .EQ. ZERO) THEN
            DO 150 J=1,N
150         SUM=SUM+W(NPT+J)*XPT(K,J)
        ELSE
            IP=PTSID(K)
            IF (IP .GT. 0) SUM=W(NPT+IP)*PTSAUX(1,IP)
            IQ=DFLOAT(NP)*PTSID(K)-DFLOAT(IP*NP)
            IF (IQ .GT. 0) THEN
                IW=1
                IF (IP .EQ. 0) IW=2
                SUM=SUM+W(NPT+IQ)*PTSAUX(IW,IQ)
            END IF
        END IF
160 W(K)=HALF*SUM*SUM
    !
    !     Calculate VLAG and BETA for the required updating of the H matrix if
    !     XPT(KNEW,.) is reinstated in the set of interpolation points.
    !
    DO 180 K=1,NPT
        SUM=ZERO
        DO 170 J=1,N
170     SUM=SUM+BMAT(K,J)*W(NPT+J)
180 VLAG(K)=SUM
    BETA=ZERO
    DO 200 J=1,NPTM
        SUM=ZERO
        DO 190 K=1,NPT
190     SUM=SUM+ZMAT(K,J)*W(K)
        BETA=BETA-SUM*SUM
        DO 200 K=1,NPT
200 VLAG(K)=VLAG(K)+SUM*ZMAT(K,J)
    BSUM=ZERO
    DISTSQ=ZERO
    DO 230 J=1,N
        SUM=ZERO
        DO 210 K=1,NPT
210     SUM=SUM+BMAT(K,J)*W(K)
        JP=J+NPT
        BSUM=BSUM+SUM*W(JP)
        DO 220 IP=NPT+1,NDIM
220     SUM=SUM+BMAT(IP,J)*W(IP)
        BSUM=BSUM+SUM*W(JP)
        VLAG(JP)=SUM
230 DISTSQ=DISTSQ+XPT(KNEW,J)**2
    BETA=HALF*DISTSQ*DISTSQ+BETA-BSUM
    VLAG(KOPT)=VLAG(KOPT)+ONE
    !
    !     KOLD is set to the index of the provisional interpolation point that is
    !     going to be deleted to make way for the KNEW-th original interpolation
    !     point. The choice of KOLD is governed by the avoidance of a small value
    !     of the denominator in the updating calculation of UPDATE.
    !
    DENOM=ZERO
    VLMXSQ=ZERO
    DO 250 K=1,NPT
        IF (PTSID(K) .NE. ZERO) THEN
            HDIAG=ZERO
            DO 240 J=1,NPTM
240         HDIAG=HDIAG+ZMAT(K,J)**2
            DEN=BETA*HDIAG+VLAG(K)**2
            IF (DEN .GT. DENOM) THEN
                KOLD=K
                DENOM=DEN
            END IF
        END IF
250 VLMXSQ=DMAX1(VLMXSQ,VLAG(K)**2)
    IF (DENOM .LE. 1.0D-2*VLMXSQ) THEN
        W(NDIM+KNEW)=-W(NDIM+KNEW)-WINC
        GOTO 120
    END IF
    GOTO 80
    !
    !     When label 260 is reached, all the final positions of the interpolation
    !     points have been chosen although any changes have not been included yet
    !     in XPT. Also the final BMAT and ZMAT matrices are complete, but, apart
    !     from the shift of XBASE, the updating of the quadratic model remains to
    !     be done. The following cycle through the new interpolation points begins
    !     by putting the new point in XPT(KPT,.) and by setting PQ(KPT) to zero,
    !     except that a RETURN occurs if MAXFUN prohibits another value of F.
    !
260 DO 340 KPT=1,NPT
        IF (PTSID(KPT) .EQ. ZERO) GOTO 340
        IF (NF .GE. MAXFUN) THEN
            NF=-1
            GOTO 350
        END IF
        IH=0
        DO 270 J=1,N
            W(J)=XPT(KPT,J)
            XPT(KPT,J)=ZERO
            do 265 m1=1,mv
265         v_temp(m1)=PQV(m1,KPT)*W(J)
            DO 270 I=1,J
                IH=IH+1
                do 270 m1=1,mv
270     HQV(m1,IH)=HQV(m1,IH)+v_temp(m1)*W(I)
        do 275 m1=1,mv
275     PQV(m1,KPT)=ZERO
        IP=PTSID(KPT)
        IQ=DFLOAT(NP)*PTSID(KPT)-DFLOAT(IP*NP)
        IF (IP .GT. 0) THEN
            XP=PTSAUX(1,IP)
            XPT(KPT,IP)=XP
        END IF
        IF (IQ .GT. 0) THEN
            XQ=PTSAUX(1,IQ)
            IF (IP .EQ. 0) XQ=PTSAUX(2,IQ)
            XPT(KPT,IQ)=XQ
        END IF
        !
        !     Set VQUAD1 to the value of the current model at the new point.
        !
        do 276 m1=1,mv
276     v_vquad(m1)=v_fbase(m1)
        IF (IP .GT. 0) THEN
            IHP=(IP+IP*IP)/2
            do 277 m1=1,mv
277         v_vquad(m1)=v_vquad(m1)+XP*(GQV(m1,IP)+HALF*XP*HQV(m1,IHP))
        END IF
        IF (IQ .GT. 0) THEN
            IHQ=(IQ+IQ*IQ)/2
            do 278 m1=1,mv
278         v_vquad(m1)=v_vquad(m1)+XQ*(GQV(m1,IQ)+HALF*XQ*HQV(m1,IHQ))
            IF (IP .GT. 0) THEN
                IW=MAX0(IHP,IHQ)-IABS(IP-IQ)
                do 279 m1=1,mv
279             v_vquad(m1)=v_vquad(m1)+XP*XQ*HQV(m1,IW)
            END IF
        END IF
        DO 280 K=1,NPT
            TEMP=ZERO
            IF (IP .GT. 0) TEMP=TEMP+XP*XPT(K,IP)
            IF (IQ .GT. 0) TEMP=TEMP+XQ*XPT(K,IQ)
            do 280 m1=1,mv
280     v_vquad(m1)=v_vquad(m1)+HALF*PQV(m1,K)*TEMP*TEMP
        !
        !     Calculate F at the new interpolation point, and set DIFF to the factor
        !     that is going to multiply the KPT-th Lagrange function when the model
        !     is updated to provide interpolation to the new function value.
        !
        DO 290 I=1,N
            W(I)=DMIN1(DMAX1(XL(I),XBASE(I)+XPT(KPT,I)),XU(I))
            IF (XPT(KPT,I) .EQ. SL(I)) W(I)=XL(I)
            IF (XPT(KPT,I) .EQ. SU(I)) W(I)=XU(I)
290     CONTINUE
        NF=NF+1
        !
        !     dfovec(n, mv, x, v_err) provides the values of the vector function v_err(x): R^n \to R^{mv}.
        !     Here: n, mv, x \in R^n are input, v_err \in R^{mv} are output.
        !call dfovec(n, mv, W, v_err)
        call fcn%evaluate(W(1:n), v_err(1:mv))
        !
        !     f_value(mv,v_err,F) provides the value of the sum of the squres of the components of v_err(x)
        !     i.e. F = sum_{i=1}^{mv} v_err_i (x)^2
        call f_value(mv,v_err(1:mv),F)
        !
        IF (IPRINT .EQ. 3) THEN
            PRINT 300, NF,F,(W(I),I=1,N)
300         FORMAT (/4X,'Function number',I6,'    F =',1PD18.10,'    The corresponding X is:'/(2X,5D15.6))
        END IF
        FVAL(KPT)=F
        do 305 m1=1,mv
305     FVAL_V(m1,KPT)=v_err(m1)
        IF (F .LT. FVAL(KOPT)) KOPT=KPT
        do 308 m1=1,mv
308     v_diff(m1)=v_err(m1)-v_vquad(m1)
        !
        !     Update the quadratic model. The RETURN from the subroutine occurs when
        !     all the new interpolation points are included in the model.
        !
        DO 310 I=1,N
            do 310 m1=1,mv
310     GQV(m1,I)=GQV(m1,I)+v_diff(m1)*BMAT(KPT,I)
        DO 330 K=1,NPT
            SUM=ZERO
            DO 320 J=1,NPTM
320         SUM=SUM+ZMAT(K,J)*ZMAT(KPT,J)
            do 322 m1=1,mv
322         v_temp(m1)=v_diff(m1)*SUM
            IF (PTSID(K) .EQ. ZERO) THEN
                do 324 m1=1,mv
324             PQV(m1,K)=PQV(m1,K)*v_temp(m1)
            ELSE
                IP=PTSID(K)
                IQ=DFLOAT(NP)*PTSID(K)-DFLOAT(IP*NP)
                IHQ=(IQ*IQ+IQ)/2
                IF (IP .EQ. 0) THEN
                    do 326 m1=1,mv
326                 HQV(m1,IHQ)=HQV(m1,IHQ)+v_temp(m1)*PTSAUX(2,IQ)**2
                ELSE
                    IHP=(IP*IP+IP)/2
                    HQ(IHP)=HQ(IHP)+TEMP*PTSAUX(1,IP)**2
                    IF (IQ .GT. 0) THEN
                        IW=MAX0(IHP,IHQ)-IABS(IQ-IP)
                        do 328 m1=1,mv
                            HQV(m1,IHQ)=HQV(m1,IHQ)+v_temp(m1)*PTSAUX(1,IQ)**2
328                     HQV(m1,IW)=HQV(m1,IW)+v_temp(m1)*PTSAUX(1,IP)*PTSAUX(1,IQ)
                    END IF
                END IF
            END IF
330     CONTINUE
        PTSID(KPT)=ZERO
340 CONTINUE
350 RETURN
    end subroutine rescue_h

    !**************************************************************************

    !
    !   Important Notice:
    !   This TRSBOX_H are modifications and based on the subroutine TRSBOX in the software
    !   BOBYQA, authored by M. J. D. Powell.
    !
    subroutine trsbox_h (n,npt,xpt,xopt,gopt,hq,sl,su,delta,&
        xnew,d,gnew,xbdi,s,hs,hred,dsq,crvmin,&
        mv,hqv,gqv,pqv,fval_v,kopt,hd1,v_temp,vquad,&
        model_update,opt_update)
    integer, intent(in) :: n,npt
    real(dp) :: xpt,xopt,gopt,hq,sl,su,delta,xnew,d,gnew,xbdi,s,hs,hred,dsq,crvmin
    integer, intent(in) :: mv
    real(dp) :: hqv,gqv,pqv,fval_v
    integer :: kopt
    real(dp) :: hd1,v_temp,vquad
    logical :: model_update, opt_update

    real(dp) :: voptmax,t,gnorm2,f_base,t1,t2,half,one,onemin,zero,delsq,qred,beta,stepsq,gredsq
    real(dp) :: gredsq0,resid,ds,shs,temp,blen,stplen,xsum,sdec,ggsav,dredsq,dredg,sredg,angbd
    real(dp) :: tempa,tempb,ratio,ssq,xsav,dhs,redmax,dhd,redsav,angt,sth,rednew,rdprev,rdnext,cth
    integer :: m1,i,ih,j,k,iterc,nact,itermax,iact,itcsav,isav,iu
    !integer :: nmax, mmax
    !parameter (nmax = 100, mmax=400)
    dimension xpt(:,:),xopt(:),gopt(:),hq(:),sl(:),su(:),&
        xnew(:),d(:),gnew(:),xbdi(:),s(:),hs(:),hred(:)
    dimension hqv(:,:),gqv(:,:),pqv(:,:),fval_v(:,:)
    dimension hd1(:),v_temp(:)
    !dimension hqv(mv,*),gqv(mv,*),pqv(mv,*),fval_v(mv,*)
    !dimension hd1(*),v_temp(*)
    integer cases

    !if (n.gt.nmax) then
    !    print *, "in TRSBOX_H, increase the dimension nmax to be at least", n
    !    stop
    !endif
    !if (mv.gt.mmax) then
    !    print *, "in TRSBOX_H, increase the dimension mmax to be at least", mv
    !    stop
    !endif

    if ((.not.model_update).and.(.not.opt_update)) go to 8

    model_update = .false.
    opt_update = .false.
    voptmax = 0.d0
    do 5 m1=1,mv
        t=FVAL_V(m1,KOPT)
        voptmax = dmax1(voptmax, dabs(t))
5   v_temp(m1)=t
    !
    ! Use the gradient at xopt to formulate \sum_i (2*f_i \nabla f_i) = 2 J^t m(x_opt)
    !
    gnorm2 = 0.d0
    do i=1,n
        GOPT(i) = 0.d0
        do m1=1,mv
            GOPT(i) = GOPT(i) + v_temp(m1)*GQV(m1,i)
        enddo
        GOPT(i) = 2.d0*GOPT(i)
        gnorm2 = gnorm2 + GOPT(i)**2
    enddo
    !
    ! Calculate the explicite Hessian.
    !
    f_base = 0.d0
    call f_value(mv,v_temp(1:mv),f_base)
    if (gnorm2.ge.1.d0) then
        ! xopt is far awary from a stationary point
        cases = 1
    elseif (f_base.le.dsqrt(gnorm2)) then
        ! xopt is close to a stationary point and zero residue
        cases = 2
    else
        ! xopt is close to a stationary point and nonzero residue
        cases = 3
    endif



    IH=0
    do j=1,n
        do i=1,j
            IH=IH+1
            if (cases.eq.1) then
                t1 = 0.d0
                do m1=1,mv
                    t1 = t1+GQV(m1,i)*GQV(m1,j)
                enddo
                HQ(IH) = 2.d0*t1
            elseif (cases.eq.2) then
                t1 = 0.d0
                do m1=1,mv
                    t1 = t1+GQV(m1,i)*GQV(m1,j)
                enddo
                HQ(IH) = 2.d0*t1
                if (i.eq.j) HQ(IH) = HQ(IH) + 1.d-3*voptmax
            else
                t1 = 0.d0
                do m1=1,mv
                    t2 = 0.d0
                    do k=1,NPT
                        t2 = t2 + XPT(k,i)*PQV(m1,k)*XPT(k,j)
                    enddo
                    t2 = t2 + HQV(m1,IH)
                    t1 = t1+(GQV(m1,i)*GQV(m1,j)+v_temp(m1)*t2)
                enddo
                HQ(IH) = 2.d0*t1
            endif
        enddo
    enddo
    !
    !     A version of the truncated conjugate gradient is applied. If a line
    !     search is restricted by a constraint, then the procedure is restarted,
    !     the values of the variables that are at their bounds being fixed. If
    !     the trust region boundary is reached, then further changes may be made
    !     to D, each one being in the two dimensional space that is spanned
    !     by the current D and the gradient of Q at XOPT+D, staying on the trust
    !     region boundary. Termination occurs when the reduction in Q seems to
    !     be close to the greatest reduction that can be achieved.
    !
    !     Set some constants.
    !
8   HALF=0.5D0
    ONE=1.0D0
    ONEMIN=-1.0D0
    ZERO=0.0D0
    !
    !     The sign of GOPT(I) gives the sign of the change to the I-th variable
    !     that will reduce Q from its value at XOPT. Thus XBDI(I) shows whether
    !     or not to fix the I-th variable at one of its bounds initially, with
    !     NACT being set to the number of fixed variables. D and GNEW are also
    !     set for the first iteration. DELSQ is the upper bound on the sum of
    !     squares of the free variables. QRED is the reduction in Q so far.
    !
    ITERC=0
    NACT=0
    DO 10 I=1,N
        XBDI(I)=ZERO
        IF (XOPT(I) .LE. SL(I)) THEN
            IF (GOPT(I) .GE. ZERO) XBDI(I)=ONEMIN
        ELSE IF (XOPT(I) .GE. SU(I)) THEN
            IF (GOPT(I) .LE. ZERO) XBDI(I)=ONE
        END IF
        IF (XBDI(I) .NE. ZERO) NACT=NACT+1
        D(I)=ZERO
10  GNEW(I)=GOPT(I)
    DELSQ=DELTA*DELTA
    QRED=ZERO
    CRVMIN=ONEMIN
    !
    !     Set the next search direction of the conjugate gradient method. It is
    !     the steepest descent direction initially and when the iterations are
    !     restarted because a variable has just been fixed by a bound, and of
    !     course the components of the fixed variables are zero. ITERMAX is an
    !     upper bound on the indices of the conjugate gradient iterations.
    !
20  BETA=ZERO
30  STEPSQ=ZERO
    DO 40 I=1,N
        IF (XBDI(I) .NE. ZERO) THEN
            S(I)=ZERO
        ELSE IF (BETA .EQ. ZERO) THEN
            S(I)=-GNEW(I)
        ELSE
            S(I)=BETA*S(I)-GNEW(I)
        END IF
40  STEPSQ=STEPSQ+S(I)**2
    IF (STEPSQ .EQ. ZERO) GOTO 190
    IF (BETA .EQ. ZERO) THEN
        GREDSQ=STEPSQ
        ITERMAX=ITERC+N-NACT
    END IF
    !      save original gredsq0
    if (ITERC.eq.0) gredsq0=GREDSQ
    if (GREDSQ.le.dmin1(1.0D-6*gredsq0,1.d-18)) goto 190
    if (GREDSQ.le. 1.0D-14*gredsq0) goto 190
    IF (GREDSQ*DELSQ .LE. dmin1(1.0D-6*QRED*QRED,1.d-18)) GOTO 190
    IF (GREDSQ*DELSQ .LE. 1.0D-14*QRED*QRED) GOTO 190
    !
    !     Multiply the search direction by the second derivative matrix of Q and
    !     calculate some scalars for the choice of steplength. Then set BLEN to
    !     the length of the the step to the trust region boundary and STPLEN to
    !     the steplength, ignoring the simple bounds.
    !
    GOTO 210
50  RESID=DELSQ
    DS=ZERO
    SHS=ZERO
    DO 60 I=1,N
        IF (XBDI(I) .EQ. ZERO) THEN
            RESID=RESID-D(I)**2
            DS=DS+S(I)*D(I)
            SHS=SHS+S(I)*HS(I)
        END IF
60  CONTINUE
    IF (RESID .LE. ZERO) GOTO 90
    TEMP=DSQRT(STEPSQ*RESID+DS*DS)
    IF (DS .LT. ZERO) THEN
        BLEN=(TEMP-DS)/STEPSQ
    ELSE
        BLEN=RESID/(TEMP+DS)
    END IF
    STPLEN=BLEN
    IF (SHS .GT. ZERO) THEN
        STPLEN=DMIN1(BLEN,GREDSQ/SHS)
    END IF
    if (STPLEN.le.1.e-30) goto 190
    !
    !     Reduce STPLEN if necessary in order to preserve the simple bounds,
    !     letting IACT be the index of the new constrained variable.
    !
    IACT=0
    DO 70 I=1,N
        IF (S(I) .NE. ZERO) THEN
            XSUM=XOPT(I)+D(I)
            IF (S(I) .GT. ZERO) THEN
                TEMP=(SU(I)-XSUM)/S(I)
            ELSE
                TEMP=(SL(I)-XSUM)/S(I)
            END IF
            IF (TEMP .LT. STPLEN) THEN
                STPLEN=TEMP
                IACT=I
            END IF
        END IF
70  CONTINUE
    !
    !     Update CRVMIN, GNEW and D. Set SDEC to the decrease that occurs in Q.
    !
    SDEC=ZERO
    IF (STPLEN .GT. ZERO) THEN
        ITERC=ITERC+1
        TEMP=SHS/STEPSQ
        IF (IACT .EQ. 0 .AND. TEMP .GT. ZERO) THEN
            CRVMIN=DMIN1(CRVMIN,TEMP)
            IF (CRVMIN .EQ. ONEMIN) CRVMIN=TEMP
        END IF
        GGSAV=GREDSQ
        GREDSQ=ZERO
        DO 80 I=1,N
            GNEW(I)=GNEW(I)+STPLEN*HS(I)
            IF (XBDI(I) .EQ. ZERO) GREDSQ=GREDSQ+GNEW(I)**2
80      D(I)=D(I)+STPLEN*S(I)
        SDEC=DMAX1(STPLEN*(GGSAV-HALF*STPLEN*SHS),ZERO)
        QRED=QRED+SDEC
    END IF
    !
    !     Restart the conjugate gradient method if it has hit a new bound.
    !
    IF (IACT .GT. 0) THEN
        NACT=NACT+1
        XBDI(IACT)=ONE
        IF (S(IACT) .LT. ZERO) XBDI(IACT)=ONEMIN
        DELSQ=DELSQ-D(IACT)**2
        IF (DELSQ .LE. ZERO) GOTO 90
        GOTO 20
    END IF
    !
    !     If STPLEN is less than BLEN, then either apply another conjugate
    !     gradient iteration or RETURN.
    !
    IF (STPLEN .LT. BLEN) THEN
        IF (ITERC .EQ. ITERMAX) GOTO 190
        If (SDEC .LE. 1.D-6*QRED) GOTO 190
        BETA=GREDSQ/GGSAV
        GOTO 30
    END IF
90  CRVMIN=ZERO
    !
    !     Prepare for the alternative iteration by calculating some scalars
    !     and by multiplying the reduced D by the second derivative matrix of
    !     Q, where S holds the reduced D in the call of GGMULT.
    !
100 IF (NACT .GE. N-1) GOTO 190
    DREDSQ=ZERO
    DREDG=ZERO
    GREDSQ=ZERO
    DO 110 I=1,N
        IF (XBDI(I) .EQ. ZERO) THEN
            DREDSQ=DREDSQ+D(I)**2
            DREDG=DREDG+D(I)*GNEW(I)
            GREDSQ=GREDSQ+GNEW(I)**2
            S(I)=D(I)
        ELSE
            S(I)=ZERO
        END IF
110 CONTINUE
    ITCSAV=ITERC
    GOTO 210
    !
    !     Let the search direction S be a linear combination of the reduced D
    !     and the reduced G that is orthogonal to the reduced D.
    !
120 ITERC=ITERC+1
    TEMP=GREDSQ*DREDSQ-DREDG*DREDG
    IF (TEMP .LE. 1.0D-4*QRED*QRED) GOTO 190
    TEMP=DSQRT(TEMP)
    DO 130 I=1,N
        IF (XBDI(I) .EQ. ZERO) THEN
            S(I)=(DREDG*D(I)-DREDSQ*GNEW(I))/TEMP
        ELSE
            S(I)=ZERO
        END IF
130 CONTINUE
    SREDG=-TEMP
    !
    !     By considering the simple bounds on the variables, calculate an upper
    !     bound on the tangent of half the angle of the alternative iteration,
    !     namely ANGBD, except that, if already a free variable has reached a
    !     bound, there is a branch back to label 100 after fixing that variable.
    !
    ANGBD=ONE
    IACT=0
    DO 140 I=1,N
        IF (XBDI(I) .EQ. ZERO) THEN
            TEMPA=XOPT(I)+D(I)-SL(I)
            TEMPB=SU(I)-XOPT(I)-D(I)
            IF (TEMPA .LE. ZERO) THEN
                NACT=NACT+1
                XBDI(I)=ONEMIN
                GOTO 100
            ELSE IF (TEMPB .LE. ZERO) THEN
                NACT=NACT+1
                XBDI(I)=ONE
                GOTO 100
            END IF
            RATIO=ONE
            SSQ=D(I)**2+S(I)**2
            TEMP=SSQ-(XOPT(I)-SL(I))**2
            IF (TEMP .GT. ZERO) THEN
                TEMP=DSQRT(TEMP)-S(I)
                IF (ANGBD*TEMP .GT. TEMPA) THEN
                    ANGBD=TEMPA/TEMP
                    IACT=I
                    XSAV=ONEMIN
                END IF
            END IF
            TEMP=SSQ-(SU(I)-XOPT(I))**2
            IF (TEMP .GT. ZERO) THEN
                TEMP=DSQRT(TEMP)+S(I)
                IF (ANGBD*TEMP .GT. TEMPB) THEN
                    ANGBD=TEMPB/TEMP
                    IACT=I
                    XSAV=ONE
                END IF
            END IF
        END IF
140 CONTINUE
    !
    !     Calculate HHD and some curvatures for the alternative iteration.
    !
    GOTO 210
150 SHS=ZERO
    DHS=ZERO
    DHD=ZERO
    DO 160 I=1,N
        IF (XBDI(I) .EQ. ZERO) THEN
            SHS=SHS+S(I)*HS(I)
            DHS=DHS+D(I)*HS(I)
            DHD=DHD+D(I)*HRED(I)
        END IF
160 CONTINUE
    !
    !     Seek the greatest reduction in Q for a range of equally spaced values
    !     of ANGT in [0,ANGBD], where ANGT is the tangent of half the angle of
    !     the alternative iteration.
    !
    REDMAX=ZERO
    ISAV=0
    REDSAV=ZERO
    IU=17.0D0*ANGBD+3.1D0
    DO 170 I=1,IU
        ANGT=ANGBD*DFLOAT(I)/DFLOAT(IU)
        STH=(ANGT+ANGT)/(ONE+ANGT*ANGT)
        TEMP=SHS+ANGT*(ANGT*DHD-DHS-DHS)
        REDNEW=STH*(ANGT*DREDG-SREDG-HALF*STH*TEMP)
        IF (REDNEW .GT. REDMAX) THEN
            REDMAX=REDNEW
            ISAV=I
            RDPREV=REDSAV
        ELSE IF (I .EQ. ISAV+1) THEN
            RDNEXT=REDNEW
        END IF
170 REDSAV=REDNEW
    !
    !     Return if the reduction is zero. Otherwise, set the sine and cosine
    !     of the angle of the alternative iteration, and calculate SDEC.
    !
    IF (ISAV .EQ. 0) GOTO 190
    IF (ISAV .LT. IU) THEN
        TEMP=(RDNEXT-RDPREV)/(REDMAX+REDMAX-RDPREV-RDNEXT)
        ANGT=ANGBD*(DFLOAT(ISAV)+HALF*TEMP)/DFLOAT(IU)
    END IF
    CTH=(ONE-ANGT*ANGT)/(ONE+ANGT*ANGT)
    STH=(ANGT+ANGT)/(ONE+ANGT*ANGT)
    TEMP=SHS+ANGT*(ANGT*DHD-DHS-DHS)
    SDEC=STH*(ANGT*DREDG-SREDG-HALF*STH*TEMP)
    IF (SDEC .LE. ZERO) GOTO 190
    !
    !     Update GNEW, D and HRED. If the angle of the alternative iteration
    !     is restricted by a bound on a free variable, that variable is fixed
    !     at the bound.
    !
    DREDG=ZERO
    GREDSQ=ZERO
    DO 180 I=1,N
        GNEW(I)=GNEW(I)+(CTH-ONE)*HRED(I)+STH*HS(I)
        IF (XBDI(I) .EQ. ZERO) THEN
            D(I)=CTH*D(I)+STH*S(I)
            DREDG=DREDG+D(I)*GNEW(I)
            GREDSQ=GREDSQ+GNEW(I)**2
        END IF
180 HRED(I)=CTH*HRED(I)+STH*HS(I)
    QRED=QRED+SDEC
    IF (IACT .GT. 0 .AND. ISAV .EQ. IU) THEN
        NACT=NACT+1
        XBDI(IACT)=XSAV
        GOTO 100
    END IF
    !
    !     If SDEC is sufficiently small, then RETURN after setting XNEW to
    !     XOPT+D, giving careful attention to the bounds.
    !
    IF (SDEC .GT. 0.01D0*QRED) GOTO 120
190 DSQ=ZERO
    DO 200 I=1,N
        XNEW(I)=DMAX1(DMIN1(XOPT(I)+D(I),SU(I)),SL(I))
        IF (XBDI(I) .EQ. ONEMIN) XNEW(I)=SL(I)
        IF (XBDI(I) .EQ. ONE) XNEW(I)=SU(I)
        D(I)=XNEW(I)-XOPT(I)
200 DSQ=DSQ+D(I)**2

    do 202 i=1,n
202 HD1(i) = 0.d0
    IH=0
    DO 204 J=1,N
        DO 204 I=1,J
            IH=IH+1
            IF (I .LT. J) HD1(J)=HD1(J)+HQ(IH)*D(I)
204 HD1(I)=HD1(I)+HQ(IH)*D(J)
    vquad= 0.d0
    do 163 i=1,n
163 vquad = vquad + D(i)*(GOPT(i)+0.5d0*HD1(i))
    if (vquad.gt.zero) then
        print *," Warning: the TR subproblem was not well solved!"
        t = 0.d0
        do i=1,n
            t = t + D(i)**2
        enddo
        print *, " vquad=", vquad, " Stepsize=",dsqrt(t)
        !         if (dsqrt(t).ge.0.5d0*DELTA) stop
    endif
    RETURN
    !
    !     The following instructions multiply the current S-vector by the second
    !     derivative matrix of the quadratic model, putting the product in HS.
    !     They are reached from three different parts of the software above and
    !     they can be regarded as an external subroutine.
    !
210 IH=0
    DO 220 J=1,N
        HS(J)=ZERO
        DO 220 I=1,J
            IH=IH+1
            IF (I .LT. J) HS(J)=HS(J)+HQ(IH)*S(I)
220 HS(I)=HS(I)+HQ(IH)*S(J)

    IF (CRVMIN .NE. ZERO) GOTO 50
    IF (ITERC .GT. ITCSAV) GOTO 150
    DO 260 I=1,N
260 HRED(I)=HS(I)
    GOTO 120
    end subroutine trsbox_h

    !**************************************************************************


    subroutine update (n,npt,bmat,zmat,ndim,vlag,beta,denom,knew,w)

    integer, intent(in) :: n,npt
    real(dp) :: bmat,zmat
    integer, intent(in) :: ndim
    real(dp) :: vlag,beta,denom
    integer :: knew
    real(dp) :: w

    dimension bmat(:,:),zmat(:,:),vlag(:),w(:)
    !
    !     The arrays BMAT and ZMAT are updated, as required by the new position
    !     of the interpolation point that has the index KNEW. The vector VLAG has
    !     N+NPT components, set on entry to the first NPT and last N components
    !     of the product Hw in equation (4.11) of the Powell (2006) paper on
    !     NEWUOA. Further, BETA is set on entry to the value of the parameter
    !     with that name, and DENOM is set to the denominator of the updating
    !     formula. Elements of ZMAT may be treated as zero if their moduli are
    !     at most ZTEST. The first NDIM elements of W are used for working space.

    real(dp) :: one,zero,ztest,temp,tempa,tempb,alpha,tau
    integer :: nptm,jl,j,k,i,jp

    !
    !     Set some constants.
    !
    ONE=1.0D0
    ZERO=0.0D0
    NPTM=NPT-N-1
    ZTEST=ZERO
    DO 10 K=1,NPT
        DO 10 J=1,NPTM
10  ZTEST=DMAX1(ZTEST,DABS(ZMAT(K,J)))
    ZTEST=1.0D-20*ZTEST
    !
    !     Apply the rotations that put zeros in the KNEW-th row of ZMAT.
    !
    JL=1
    DO 30 J=2,NPTM
        IF (DABS(ZMAT(KNEW,J)) .GT. ZTEST) THEN
            TEMP=DSQRT(ZMAT(KNEW,1)**2+ZMAT(KNEW,J)**2)
            TEMPA=ZMAT(KNEW,1)/TEMP
            TEMPB=ZMAT(KNEW,J)/TEMP
            DO 20 I=1,NPT
                TEMP=TEMPA*ZMAT(I,1)+TEMPB*ZMAT(I,J)
                ZMAT(I,J)=TEMPA*ZMAT(I,J)-TEMPB*ZMAT(I,1)
20          ZMAT(I,1)=TEMP
        END IF
        ZMAT(KNEW,J)=ZERO
30  CONTINUE
    !
    !     Put the first NPT components of the KNEW-th column of HLAG into W,
    !     and calculate the parameters of the updating formula.
    !
    DO 40 I=1,NPT
        W(I)=ZMAT(KNEW,1)*ZMAT(I,1)
40  CONTINUE
    ALPHA=W(KNEW)
    TAU=VLAG(KNEW)
    VLAG(KNEW)=VLAG(KNEW)-ONE
    !
    !     Complete the updating of ZMAT.
    !
    TEMP=DSQRT(DENOM)
    TEMPB=ZMAT(KNEW,1)/TEMP
    TEMPA=TAU/TEMP
    DO 50 I=1,NPT
50  ZMAT(I,1)=TEMPA*ZMAT(I,1)-TEMPB*VLAG(I)
    !
    !     Finally, update the matrix BMAT.
    !
    DO 60 J=1,N
        JP=NPT+J
        W(JP)=BMAT(KNEW,J)
        TEMPA=(ALPHA*VLAG(JP)-TAU*W(JP))/DENOM
        TEMPB=(-BETA*W(JP)-TAU*VLAG(JP))/DENOM
        DO 60 I=1,JP
            BMAT(I,J)=BMAT(I,J)+TEMPA*VLAG(I)+TEMPB*W(I)
            IF (I .GT. NPT) BMAT(JP,I-NPT)=BMAT(I,J)
60  CONTINUE
    RETURN
    end subroutine update

    !**************************************************************************

    subroutine f_value(mv,v_err,F)
    integer, intent(in) :: mv
    real(dp), dimension(:), intent(in) :: v_err
    real(dp), intent(out) :: F

    integer :: m1

    F = 0.0d0
    do m1 = 1,mv
        F = F + v_err(m1)**2
    end do

    return
    end subroutine f_value

    end module dfbols


