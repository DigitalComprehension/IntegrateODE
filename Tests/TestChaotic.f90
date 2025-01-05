! The three variable Lorenz system. This equation comes from ChaosBook and can
! be found at https://chaosbook.org in the exercises for Chapter 2.
!
! This system is described by the following system of three equations:
! x1' = -10(x1-x2), x1(0) = -8
! x2' = 28x1 - x2 - x1*x3, x2(0) = 8
! x3' = x1*x2 - (8/3)*x3, x3(0) = 27
!
! For large invervals of integration (i.e. from t=0 to t=50) high precision
! calculations still result in a completley erroneous solution, so a smaller
! interval must be used for any  meaningful results. Regardless, this test will
! allow us to determine how the integrator program handles a chaotic system in
! which neighboring trajectories diverge exponentially.
!
! Source: Solving Ordinary Differential Equations I: Nonstiff Problems

program TestChaotic
        use IntegrateODE

        implicit none

        real(kind=double) :: t0, tf, x0(3)
        integer :: num_vars, method
        real(kind=double) :: rtol, atol
        procedure(dxdt), pointer :: derivs

        integer :: num_points
        real(kind=double), allocatable :: t(:), x(:,:)
        integer :: fout, i

        t0 = 0
        tf = 16
        x0(1) = -8.0d0
        x0(2) = 8.0d0
        x0(3) = 27.0d0
        num_vars = 3
        method = 110
        rtol = 1.0d-6
        atol = 1.0d-8
        derivs => ChaoticDeriv

        call Integrate(t0, tf, x0, num_vars, method, rtol, atol, derivs, &
                num_points, t, x)

        open(newunit=fout, file="TestChaotic.dat", action="WRITE", &
                status="REPLACE")

        do i = 1, num_points
                write(fout,*) t(i), x(1,i), x(2,i), x(3,i)
        end do

        stop 0

contains
        subroutine ChaoticDeriv(t, x, dx)
                implicit none

                real(kind=double), intent(in) :: t, x(:)
                real(kind=double), intent(out) :: dx(:)

                dx(1) = -10.0d0 * (x(1) - x(2))
                dx(2) = 28.0d0*x(1) - x(2) - x(1)*x(3)
                dx(3) = x(1)*x(2) - (8.0d0/3.0d0)*x(3)
                
                return
        end subroutine ChaoticDeriv

end program TestChaotic
