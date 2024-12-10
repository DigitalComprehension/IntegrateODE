! A three variable chaotic system. This equation comes from ChaosBook and can
! be found at https://chaosbook.org in the exercises for Chapter 2.
!
! This system is described by the equation x''' + 0.6 x'' + x' - |x| + 1 = 0
! It can be rewritten as the following system of three equations:
! x1' = x2, x1(0) = 0
! x2' = x3, x2(0) = 0
! x3' = -0.6 x3 - x2 + |x1| - 1, x3(0) = 0
!
! With these initial conditions, the value of the function x at t = 12 is
! 0.8462071873, all digits significant. This will allow us to determine how the
! integrator program handles a chaotic system in which neighboring trajectories
! diverge exponentially. Tolerance must be adjusted to obtain the desired
! precision.

program TestChaotic
        use IntegrateODE

        implicit none

        real(kind=double) :: t0, tf, x0(3)
        integer :: num_vars, method
        integer :: num_steps
        ! num_steps should be replaced by rtol and atol when adaptive step
        ! sizing is implemented
        procedure(dxdt), pointer :: derivs

        integer :: num_points
        real(kind=double), allocatable :: t(:), x(:,:)
        integer :: fout, i

        t0 = 0
        tf = 12
        x0(1) = 0
        x0(2) = 0
        x0(3) = 0
        num_vars = 3
        method = 101
        num_steps = 100
        derivs => ChaoticDeriv

        call Integrate(t0, tf, x0, num_vars, method, num_steps, derivs, &
                num_points, t, x)

        open(newunit=fout, file="TestChaotic.dat", action="WRITE", &
                status="REPLACE")

        do i = 1, num_points
                write(fout,*) t(i), x(1,i)
        end do

        stop 0

contains
        subroutine ChaoticDeriv(t, x, dx)
                implicit none

                real(kind=double), intent(in) :: t, x(:)
                real(kind=double), intent(out) :: dx(:)

                dx(1) = x(2)
                dx(2) = x(3)
                dx(3) = -0.6*x(3) - x(2) + abs(x(1)) - 1
                
                return
        end subroutine ChaoticDeriv

end program TestChaotic
