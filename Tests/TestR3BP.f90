! A four variable system which describes a restricted three body problem. With
! the initial conditions given it results in an Arenstorf orbit. This equation
! comes from Solving Ordinary Differential Equations I: Nonstiff Problems by
! Hairer, Nørsett, and Wanner. It can be found in the beginning of Chapter 2.
!
! This system considers two bodies of masses μ and 1-μ (i.e. a planet and moon)
! in circular rotation in the plane. We track the motion of a third body of
! negligable mass (i.e. a satellite) moving in the same plane.
!
! This system is governed by two second order equations:
! y1'' = y1 + 2y2' - (1-μ) ((y1-μ) / D1) - μ((y1+(1-μ)) / D2)
! y2'' = y2 - 2y1' - (1-μ) (y2/D1) - μ(y2/D2)
! Where D1 = ((y1-μ)^2 + y2^2)^(3/2) and D2 = ((y1-(1-μ))^2 + y2^2)^(3/2)
!
! It can be rewritten as the following system of four equations:
! x1' = x3, x1(0) = 0.994
! x2' = x4, x2(0) = 0
! x3' = x1 + 2x4 - (1-μ) ((x1-μ) / ((x1-μ)^2 + x2^2)^(3/2))
!       - μ((x1+(1-μ)) / ((x1-(1-μ))^2 + x2^2)^(3/2)), x3(0) = 0
! x4' = x2 - 2x3 - (1-μ)(x2 / ((x1-μ)^2 + x2^2)^(3/2))
!       - μ(x2 / (x1+(1-μ)^2 + x2^2)^(3/2))
!       x4(0) = −2.00158510637908252240537862224
!
! With these initial conditions, the system is periodic with a period
! 17.0652165601579625588917206249, all digits significant. There are two
! singular points at the massive bodies, located at x1,x2 = (μ,0) and
! x1,x2 = (1-μ,0), around which large steps result in significant error
! accumulation.
!
! It will likely be necessary to allow the user to tell the program to use 128
! bit floating point precision in order to get full accuracy out of this
! problem, but implementing that on top of the program may be challenging.

program TestR3BP
        use IntegrateODE

        implicit none

        real(kind=double) :: t0, tf, x0(4)
        integer :: num_vars, method
        integer :: num_steps
        ! num_steps should be replaced by rtol and atol when adaptive step
        ! sizing is implemented
        procedure(dxdt), pointer :: derivs

        integer :: num_points
        real(kind=double), allocatable :: t(:), x(:,:)
        integer :: fout, i


        t0 = 0
        tf = 17.0652165601579625588917206249d0
        x0(1) = 0.994
        x0(2) = 0
        x0(3) = 0
        x0(4) = -2.00158510637908252240537862224d0
        num_vars = 4
        method = 101
        num_steps = 24000
        derivs => R3BPDeriv

        call Integrate(t0, tf, x0, num_vars, method, num_steps, derivs, &
                num_points, t, x)

        open(newunit=fout, file="TestR3BP.dat", action="WRITE", &
                status="REPLACE")

        do i = 1, num_points
                write(fout,*) t(i), x(1,i), x(2,i)
        end do

        stop 0

contains
        subroutine R3BPDeriv(t, x, dx)
                implicit none

                real(kind=double), intent(in) :: t, x(:)
                real(kind=double), intent(out) :: dx(:)

                real(kind=double), parameter :: MU = 0.012277471d0

                dx(1) = x(3)
                dx(2) = x(4)
                dx(3) = x(1) + 2*x(4) - (1-MU)*((x(1)-MU) / ((x(1)-MU)**2 + &
                        x(2)**2)**1.5) - MU*((x(1)+(1-MU)) / &
                        ((x(1)+(1-MU))**2 + x(2)**2)**1.5)
                dx(4) = x(2) - 2*x(3) - (1-MU)*(x(2) / ((x(1)-MU)**2 + &
                        x(2)**2)**1.5) - MU*(x(2) / ((x(1)+(1-MU))**2 + &
                        x(2)**2)**1.5)

                return
        end subroutine R3BPDeriv

end program TestR3BP
