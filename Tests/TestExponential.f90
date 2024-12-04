! A simple one variable system which can model either exponential growth or
! decay depending on a single parameter.
!
! This system is governed by the equation:
! x' = kx, x(0) = 1
!
! Depending on the choice of parameter, this system can potentially grow
! at a rapidly increasing rate or asymptotically approach zero, which challenge
! the integration routine in different ways.
!
! Because this system has an analytic solution, the solution is calculated
! directly and output next to the numerical evaluation for error analysis.

program TestExponential
        use IntegrateODE

        implicit none

        real(kind=double) :: t0, tf, x0(1)
        integer :: num_vars, method
        integer :: num_steps
        ! num_steps should be replaced by rtol and atol when adaptive step
        ! sizing is implemented
        procedure(dxdt), pointer :: derivs

        integer :: num_points
        real(kind=double), allocatable :: t(:), x(:,:)
        integer :: fout, i

        t0 = 0
        tf = 1
        x0(1) = 1
        num_vars = 1
        method = 101
        num_steps = 10
        derivs => ExpDeriv

        call Integrate(t0, tf, x0, num_vars, method, num_steps, derivs, &
                num_points, t, x)

        open(newunit=fout, file="TestExponential.dat", action="WRITE", &
                status="REPLACE")

        do i = 1, num_points
                write(fout,*) t(i), x(1,i), exp(-1.0d0*t(i))
        end do

        stop 0

contains
        subroutine ExpDeriv(t, x, dx)
                implicit none

                real(kind=double), intent(in) :: t, x(:)
                real(kind=double), intent(out) :: dx(:)

                real(kind=double), parameter :: k = -1.0d0

                dx(1)= k*x(1)
                
                return
        end subroutine ExpDeriv

end program TestExponential
