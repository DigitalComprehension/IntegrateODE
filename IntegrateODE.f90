! Interface to the IntegrateODE library
!
! The Integrate function accepts the variable method, an integer code which
! corresponds to the chosen algorithm. Currently implemented algorithms are:
! +------+------------------+-------+
! | Code |      Method      | Order |
! +------+------------------+-------+
! |  100 | Euler            |     1 |
! |  101 | Midpoint         |     2 |
! |  110 | Bogacki–Shampine |     3 |
! |  130 | Dormand-Prince   |     5 |
! +------+------------------+-------+
!
! Each method has a corresponding Algorithm file which contains detailed
! information on its formula and usage.
!
! The output is given in a derived type Output which is given in the module.
! It must be given to the Integrate function so that it can be filled by the
! algorithm program and accessed by the user. Memory allocation is handeled
! inside the process.
!
! The Output type consists of three parameters:
!       num_points is the number of points calculated, used to loop through
!               the array without overstepping the bounds. If it is set to -1
!               the process has failed.
!       t is an array holding the calculated values for the independant
!               variable. Its dimension is one and its extent is num_points.
!       x is an array holding the calculated values for the dependant variables.
!               Its dimension is two and its extent is num_vars x num_points.


module IntegrateODE
        use, intrinsic :: iso_fortran_env
        
        use AlgEuler, only: EulerController
        use AlgMidpoint, only: MidpointController
        use AlgBogackiShampine, only: BogackiShampineController
        use AlgDormandPrince, only: DormandPrinceController
        
        implicit none

        integer, parameter :: double = selected_real_kind(real64)

        ! Interface which describes the form of the user supplied subroutine
        ! which is given through derivs. Given a point (t,x) in the state space
        ! the function returns dx, the derivative of each dependant variable.
        abstract interface
                subroutine dxdt(t,x,dx)
                        import
                        real(kind=double), intent(in) :: t, x(:)
                        real(kind=double), intent(out) :: dx(:)
                end subroutine dxdt
        end interface

contains
        ! Function called by user to initiate numerical integration. Passes
        ! user arguments to the appropriate algorithm controller based on
        ! method parameter.
        subroutine Integrate(t0, tf, x0, num_vars, method, rtol, atol, &
                        derivs, num_points, t, x)

                real(kind=double), intent(in) :: t0, tf, x0(:)

                integer, intent(in) :: num_vars, method

                real(kind=double), intent(in) :: rtol, atol

                procedure(dxdt), pointer :: derivs

                integer, intent(out) :: num_points
                real(kind=double), allocatable, intent(out) :: t(:), x(:,:)

                ! Call subroutine in algorithm file based on method
                select case (method)
                        case (100)
                                call EulerController(t0, tf, x0, num_vars, &
                                        rtol, atol, derivs, num_points, t, x)
                        case (101)
                                call MidpointController(t0, tf, x0, num_vars, &
                                        rtol, atol, derivs, num_points, t, x)
                        case (110)
                                call BogackiShampineController(t0, tf, x0, num_vars, &
                                        rtol, atol, derivs, num_points, t, x)
                        case (130)
                                call DormandPrinceController(t0, tf, x0, num_vars, &
                                        rtol, atol, derivs, num_points, t, x)
                        case default
                                write(*,*) "Error: Chosen method is invalid"
                                write(*,*) "Exiting..."

                                num_points = -1 ! Signal error to user
                end select

        end subroutine Integrate

end module IntegrateODE
