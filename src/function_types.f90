
    module function_types
    use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_f_pointer
    use, intrinsic :: iso_fortran_env, only: dp => real64

    ! This module contains data types that can be used with
    ! root finding or minimization routines.
    ! Two methods are provided:
    ! (1) Functors, which are a class which defines the "evaluate" procedure
    !     and sometimes an additional procedure for the derivative, gradient
    !     or jacobian.  The user then needs to extend these classes to define
    !     the function (and optionally derivative/gradient/jacobian).  The
    !     user can then add to the extended class any parameters needed.
    ! (2) function_info data types which contain a pointer to the function
    !     and a pointer to any parameters that are used (using type c_ptr).
    !     The user then needs to define the function/subroutines, and inside
    !     those routines, the c_ptr can be converted into whatever type the
    !     user's parameters are stored.
    !
    ! Functor types:
    ! --------------------------------------------------------------------
    ! functor                   function of 1 variable
    ! functor_fdf               function of 1 variable and its derivative
    ! multi_functor             function of n variables
    ! multi_functor_fdf         function of n variables and its gradient
    ! multi_vfunctor            m functions of n variables
    ! multi_vfunctor_fdf        m functions of n variables, with jacobian
    !
    ! function_info data types:
    ! --------------------------------------------------------------------
    ! function_info             function of 1 variable
    ! function_fdf_info         function of 1 variable and its derivative
    ! multi_function_info       function of n variables
    ! multi_function_fdf_info   function of n variables and its gradient
    ! multi_vfunction_info      m functions of n variables
    ! multi_vfunction_fdf_info  m functions of n variables, with jacobian

    implicit none

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! function of 1 variable
    ! in extended type, need to define evaluate
    type, public, abstract :: functor
    contains
        procedure(functor_evaluate), deferred :: evaluate
    end type functor

    ! interface for function evaluation y = f(x)
    abstract interface
        function functor_evaluate(obj, x)
        import :: functor, dp
        class(functor), intent(in) :: obj
        real(dp), intent(in) :: x
        real(dp) :: functor_evaluate
        end function functor_evaluate
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! function of 1 variable and its derivative
    ! in extended type, need to define evaluate and evaluate_deriv
    type, public, extends(functor), abstract :: functor_fdf
    contains
        !procedure(functor_fdf_evaluate), deferred :: evaluate
        procedure(functor_fdf_evaluate), deferred :: evaluate_deriv
    end type functor_fdf

    ! interface for function evaluation y = f(x) [ and y = f'(x)]
    abstract interface
        function functor_fdf_evaluate(obj, x)
        import :: functor_fdf, dp
        class(functor_fdf), intent(in) :: obj
        real(dp), intent(in) :: x
        real(dp) :: functor_fdf_evaluate
        end function functor_fdf_evaluate
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! function of n variables
    ! in extended type, need to define evaluate
    type, public, abstract :: multi_functor
    contains
        procedure(multi_functor_evaluate), deferred :: evaluate
    end type multi_functor

    ! interface for function evaluation y = f(x)
    abstract interface
        function multi_functor_evaluate(obj, x)
        import :: multi_functor, dp
        class(multi_functor), intent(in) :: obj
        real(dp), dimension(:), intent(in) :: x
        real(dp) :: multi_functor_evaluate
        end function multi_functor_evaluate
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! function of n variables, with gradient
    ! in extended type, need to define evaluate
    type, public, extends(multi_functor), abstract :: multi_functor_fdf
    contains
        !procedure(multi_functor_fdf_evaluate), deferred :: evaluate
        procedure(multi_functor_fdf_evaluate_gradient), deferred :: evaluate_gradient
    end type multi_functor_fdf

    ! interface for subroutine evaluate(x, f, g)
    abstract interface
        subroutine multi_functor_fdf_evaluate_gradient(obj, x, g)
        import :: multi_functor_fdf, dp
        class(multi_functor_fdf), intent(in) :: obj
        real(dp), dimension(:), intent(in) :: x
        real(dp), dimension(:), intent(out) :: g
        end subroutine multi_functor_fdf_evaluate_gradient
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! m functions of n variables
    ! m doesn't have to equal n
    ! in extended type, need to define evaluate
    type, public, abstract :: multi_vfunctor
    contains
        procedure(multi_vfunctor_evaluate), deferred :: evaluate
    end type multi_vfunctor

    ! interface for function evaluation
    abstract interface
        subroutine multi_vfunctor_evaluate(obj, x, fvec)
        import :: multi_vfunctor, dp
        class(multi_vfunctor), intent(in) :: obj
        real(dp), dimension(:), intent(in) :: x
        real(dp), dimension(:), intent(out) :: fvec
        end subroutine multi_vfunctor_evaluate
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! m functions of n variables, with jacobian
    ! m doesn't have to equal n
    ! in extended type, need to define evaluate and evaluate_deriv
    type, public, extends(multi_vfunctor), abstract :: multi_vfunctor_fdf
    contains
        !procedure(multi_vfunctor_fdf_evaluate), deferred :: evaluate
        procedure(multi_vfunctor_fdf_evaluate_jacob), deferred :: evaluate_jacobian
    end type multi_vfunctor_fdf

    ! interface for subroutine call to evaluate jacobian
    abstract interface
        subroutine multi_vfunctor_fdf_evaluate_jacob(obj, x, fjac)
        import :: multi_vfunctor_fdf, dp
        class(multi_vfunctor_fdf), intent(in) :: obj
        real(dp), dimension(:), intent(in) :: x
        real(dp), dimension(:,:), intent(out) :: fjac
        end subroutine multi_vfunctor_fdf_evaluate_jacob
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! single variable function f(x)
    ! i.e., function of 1 variable
    type, public, extends(functor) :: function_info
        procedure(function_evaluate), nopass, pointer :: fcn => NULL()
        type(c_ptr) :: params
    contains
        procedure :: evaluate => function_info_eval
    end type function_info

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! single variable function f(x) and its derivative f'(x)
    ! i.e., function of 1 variable and it's derivative
    type, public, extends(function_info) :: function_fdf_info
        procedure(function_evaluate), nopass, pointer :: fcn_deriv => NULL()
    contains
        procedure :: evaluate_deriv => function_fdf_info_eval_deriv
    end type function_fdf_info

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! multi-variable function f(x)
    ! i.e., function of n variables
    type, public, extends(multi_functor) :: multi_function_info
        procedure(multi_function_evaluate), nopass, pointer :: fcn => NULL()
        type(c_ptr) :: params
    contains
        procedure :: evaluate => multi_function_info_eval
    end type multi_function_info

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! multi-variable function and its gradient
    ! i.e., function of n variables and its gradient
    type, public, extends(multi_function_info) :: multi_function_fdf_info
        procedure(multi_function_fdf_evaluate_gradient), nopass, pointer :: fcn_grad => NULL()
    contains
        procedure :: evaluate_gradient => multi_function_fdf_info_eval_gradient
    end type multi_function_fdf_info

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! multi-variable functions
    ! i.e., m functions of n variables, m doesn't have to equal n
    type, public, extends(multi_vfunctor) :: multi_vfunction_info
        procedure(multi_vfunction_evaluate), nopass, pointer :: fcn => NULL()
        type(c_ptr) :: params
    contains
        procedure :: evaluate => multi_vfunction_info_eval
    end type multi_vfunction_info

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! multi-variable functions with jacobian
    ! i.e., m functions of n variables and the jacobian
    type, public, extends(multi_vfunction_info) :: multi_vfunction_fdf_info
        procedure(multi_vfunction_fdf_evaluate_jacobian), nopass, pointer :: fcn_jac => NULL()
    contains
        procedure :: evaluate_jacobian => multi_vfunction_fdf_info_eval_jacobian
    end type multi_vfunction_fdf_info

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    ! interface for function, y = f(x, params)
    ! x = scalar, y = scalar
    abstract interface
        function function_evaluate(x, params)
        use, intrinsic :: iso_c_binding, only: c_ptr
        import :: dp
        real(dp), intent(in) :: x
        type(c_ptr), intent(in) :: params
        real(dp) :: function_evaluate
        end function function_evaluate
    end interface

    ! interface for function y = f(x, params)
    ! x = vector, y = scalar
    abstract interface
        function multi_function_evaluate(x, params)
        use, intrinsic :: iso_c_binding, only: c_ptr
        import :: dp
        real(dp), dimension(:), intent(in) :: x
        type(c_ptr), intent(in) :: params
        real(dp) :: multi_function_evaluate
        end function multi_function_evaluate
    end interface

    ! interface for gradient subroutine f(x, params, g)
    ! x = vector, g = gradient
    abstract interface
        subroutine multi_function_fdf_evaluate_gradient(x, params, g)
        use, intrinsic :: iso_c_binding, only: c_ptr
        import :: dp
        real(dp), dimension(:), intent(in) :: x
        type(c_ptr), intent(in) :: params
        real(dp), dimension(:), intent(out) :: g
        end subroutine multi_function_fdf_evaluate_gradient
    end interface

    ! interface for function subroutine f(x, params, fvec)
    ! x = vector, fvec = function values
    abstract interface
        subroutine multi_vfunction_evaluate(x, params, fvec)
        use, intrinsic :: iso_c_binding, only: c_ptr
        import :: dp
        real(dp), dimension(:), intent(in) :: x
        type(c_ptr), intent(in) :: params
        real(dp), dimension(:), intent(out) :: fvec
        end subroutine multi_vfunction_evaluate
    end interface

    ! interface for subroutine to evaluate jacobian
    ! x = vector, fjac = jacobian
    abstract interface
        subroutine multi_vfunction_fdf_evaluate_jacobian(x, params, fjac)
        use, intrinsic :: iso_c_binding, only: c_ptr
        import :: dp
        real(dp), dimension(:), intent(in) :: x
        type(c_ptr), intent(in) :: params
        real(dp), dimension(:,:), intent(out) :: fjac
        end subroutine multi_vfunction_fdf_evaluate_jacobian
    end interface

    ! ---------------------------------------------------------------
    ! ---------------------------------------------------------------

    contains

    !**************************************************************************
    ! function function_info_eval
    !**************************************************************************
    ! Evaluate the single-variable function with the associated parameters
    function function_info_eval(obj, x) result(y)
    class(function_info), intent(in) :: obj
    real(dp), intent(in) :: x
    real(dp) :: y         ! output

    y = obj%fcn( x, obj%params )

    end function function_info_eval

    !**************************************************************************
    ! function multi_function_info_eval
    !**************************************************************************
    ! Evaluate the multi-variable function with the associated parameters
    function multi_function_info_eval(obj, x) result(y)
    class(multi_function_info), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp) :: y         ! output

    y = obj%fcn( x, obj%params )

    end function multi_function_info_eval

    !**************************************************************************
    ! function function_fdf_info_eval_deriv
    !**************************************************************************
    ! Evaluate the derivative of single-variable function
    function function_fdf_info_eval_deriv(obj, x) result(y)
    class(function_fdf_info), intent(in) :: obj
    real(dp), intent(in) :: x
    real(dp) :: y         ! output

    y = obj%fcn_deriv( x, obj%params )

    end function function_fdf_info_eval_deriv


    !**************************************************************************
    ! subroutine multi_function_fdf_info_eval_gradient
    !**************************************************************************
    ! Evaluate gradient of multi-variable function
    subroutine multi_function_fdf_info_eval_gradient(obj, x, g)
    class(multi_function_fdf_info), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(out) :: g

    call obj%fcn_grad( x, obj%params, g )

    end subroutine multi_function_fdf_info_eval_gradient

    !**************************************************************************
    ! subroutine multi_vfunction_info_eval
    !**************************************************************************
    ! Evaluate gradient of multi-variable function
    subroutine multi_vfunction_info_eval(obj, x, fvec)
    class(multi_vfunction_info), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:), intent(out) :: fvec

    call obj%fcn( x, obj%params, fvec )

    end subroutine multi_vfunction_info_eval

    !**************************************************************************
    ! subroutine multi_vfunction_fdf_info_eval_jacobian
    !**************************************************************************
    ! Evaluate jacobian
    subroutine multi_vfunction_fdf_info_eval_jacobian(obj, x, fjac)
    class(multi_vfunction_fdf_info), intent(in) :: obj
    real(dp), dimension(:), intent(in) :: x
    real(dp), dimension(:,:), intent(out) :: fjac

    call obj%fcn_jac( x, obj%params, fjac )

    end subroutine multi_vfunction_fdf_info_eval_jacobian

    end module function_types

