! A two variable system which models a parabolic trajectory.
!
! This system is governed by the equations:
! x' = v, x(0) = 0
! v' = -g, v(0) = 5g
!
! The initial conditions have been chosen such that the trajectory should reach
! a position of zero at exactly 10 seconds. The steepness of the trajectory can
! be adjusted through the parameter g without changing this, so long as the
! change is made in both the initial conditions and the function evaluation.
!
! Because this system has an analytic solution, the solution is calculated
! directly and output next to the numerical evaluation for error analysis.
!
! Methods of order higher than 2 do this problem in one or two steps, which
! skips over most of the trajectory. A maximum step size parameter should be
! implemented into the Integrate function so that this can be controlled.

program TestProjectile
        use IntegrateODE

        implicit none

        real(kind=double) :: t0, tf, x0(2)
        integer :: num_vars, method
        real(kind=double) :: rtol, atol
        procedure(dxdt), pointer :: derivs

        integer :: num_points
        real(kind=double), allocatable :: t(:), x(:,:)
        integer :: fout, i

        real(kind=double), parameter :: g = 9.80665

        t0 = 0
        tf = 10
        x0(1) = 0
        x0(2) = 5*g
        num_vars = 2
        method = 101
        rtol = 1.0d-3
        atol = 1.0d-6
        derivs => ProjectileDeriv

        call Integrate(t0, tf, x0, num_vars, method, rtol, atol, derivs, &
                num_points, t, x)

        open(newunit=fout, file="TestProjectile.dat", action="WRITE", &
                status="REPLACE")

        do i = 1, num_points
                write(fout,*) t(i), x(1,i), (x0(2)*t(i)-0.5*g*t(i)**2)
        end do

        stop 0

contains
        subroutine ProjectileDeriv(t, x, dx)
                implicit none

                real(kind=double), intent(in) :: t, x(:)
                real(kind=double), intent(out) :: dx(:)

                real(kind=double), parameter :: g = 9.80665

                dx(1) = x(2)
                dx(2) = -g
                
                return
        end subroutine ProjectileDeriv

end program TestProjectile
