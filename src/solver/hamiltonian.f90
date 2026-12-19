module hamiltonian
    use :: typedef, only:wp
    use :: grid_util, only:grid_params
    use :: system_util, only:system
    use :: functor, only:real_functor
    use :: phys_const, only: &
        cdd => const_cdd, &
        pi => const_pi, &
        one_third => frac_one_third, &
        gLHY => const_gamma_LHY, &
        gcont => const_g_cont, &
        m => const_m

    use, intrinsic :: iso_fortran_env, only: stderr => error_unit

    implicit none
    private

    type, public :: H_GPe
        !!Hamiltionian in the extended Gross-Pitaievskii equation
        real(wp), allocatable :: vdd(:, :, :)
        !!term from dipole dipole interaciton
        real(wp), allocatable :: n(:, :, :)
        !!tabelarized square of the norm of wavefunction
        real(wp), allocatable :: V_ext(:, :, :)
        !!tablearized external trap potential V_ext(x,y,z)

    contains
        procedure, public :: init => init_HGPe
        procedure, public :: apply => apply_HGPe
        procedure, public :: find_E => energy_HGPe
    end type

    !TODO: public only for testing purposes. Possible to to change?
    public :: laplaceian
    public :: vdd_boundary

    interface
        module subroutine laplaceian(gr, psi_in, psi_out)
            !!calculate the laplaceian of a complex-valued function psi_in
            !!and write the result to psi_out
            !!function is approximated by values on a grid with gr
            !!for inside points use central approximation of 2nd derrivative
            !!for pointst at the boundary use oneside approximation persevering accuracy
            type(grid_params), intent(in) :: gr
            complex(wp), intent(in) :: psi_in(:, :, :)
            complex(wp), intent(out) :: psi_out(:, :, :)
        end subroutine laplaceian

        module subroutine vdd_boundary(arr, gr, dens)
            !! calculate the integral of the opsition space probability density
            !! dens, with the 1/4/pi/|r| kernel
            !! for the points at the boundary of 3D grid arr
            real(wp), intent(out) :: arr(:, :, :)
            !! array which's boundaryu to populate
            type(grid_params), intent(in) :: gr
            !! grid in use
            real(wp), intent(in) :: dens(:, :, :)
            !! probability density in the position space
        end subroutine vdd_boundary
    end interface
contains

    !TODO: ensure that the density is in pair with the wavefunction
    !the density refresh is not yet implemented

    subroutine apply_HGPe(H, gr, sys, no_recalc)
        class(H_GPe), intent(inout) :: H
        type(grid_params), intent(in) :: gr
        type(system), intent(inout) :: sys
        logical, optional, intent(in) :: no_recalc

        complex(wp), allocatable :: psi_copy(:, :, :)

        !Refresh the stored density
        !additional saety check. Fail if the dimension were to not agree
        !instead of silent reallocation on assgnment
        if (present(no_recalc)) then
            if (.not. no_recalc) then
                H%n(:, :, :) = abs(sys%psi)**2
                call V_dd(H, gr)
            end if
        else
            H%n(:, :, :) = abs(sys%psi)**2
            call V_dd(H, gr)
        end if

        !TODO: consider doing something smarter
        !allocation on assignment
        psi_copy = sys%psi
        call laplaceian(gr, psi_copy, sys%psi)

        sys%psi = -0.5_wp/m*sys%psi
        sys%psi = sys%psi + (H%V_ext + gcont*H%n + gLHY*H%n*abs(psi_copy) + H%vdd)*psi_copy

        !boundary conditions enforcement
        sys%psi(1, :, :) = 0
        sys%psi(size(sys%psi, 1), :, :) = 0
        sys%psi(:, 1, :) = 0
        sys%psi(:, size(sys%psi, 2), :) = 0
        sys%psi(:, :, 1) = 0
        sys%psi(:, :, size(sys%psi, 3)) = 0
    end subroutine apply_HGPe

    subroutine energy_HGPe(H, gr, sys, E, no_recalc, &
                           contact, contact_ext, dipole, kinetic, ext, &
                           dipole_inner_left, dipole_inner_right)

        class(H_GPe), intent(inout) :: H
        type(grid_params), intent(in) :: gr
        type(system), intent(in) :: sys
        complex(wp), intent(out) :: E
        logical(wp), optional, intent(in) :: no_recalc
        complex(wp), optional, intent(out) :: contact
        complex(wp), optional, intent(out) :: contact_ext
        complex(wp), optional, intent(out) :: dipole
        complex(wp), optional, intent(out) :: kinetic
        complex(wp), optional, intent(out) :: ext
        complex(wp), optional, intent(out) :: dipole_inner_left
        complex(wp), optional, intent(out) :: dipole_inner_right

        type(system) :: sys_copy
        real(wp) :: dV

        !Refresh the stored density
        !additional saety check. Fail if the dimension were to not agree
        !instead of silent reallocation on assgnment
        if (present(no_recalc)) then
            if (.not. no_recalc) then
                H%n(:, :, :) = abs(sys%psi)**2
                call V_dd(H, gr)
            end if
        else
            H%n(:, :, :) = abs(sys%psi)**2
            call V_dd(H, gr)
        end if

        call sys_copy%copy(sys)
        call laplaceian(gr, sys%psi, sys_copy%psi)

        dV = gr%dr(1)*gr%dr(2)*gr%dr(3)

        !kinetic part
        if (present(kinetic)) then
            kinetic = -0.5_wp/m*dV*sum(conjg(sys%psi)*sys_copy%psi)
            E = kinetic
        else
            E = -0.5_wp/m*dV*sum(conjg(sys%psi)*sys_copy%psi)
        end if

        !external potential part
        if (present(ext)) then
            ext = dV*sum(H%n*H%V_ext)
            E = E + ext
        else
            E = E + dV*sum(H%n*H%V_ext)
        end if

        !contact potential
        if (present(contact)) then
            contact = dV*0.5_wp*gcont*sum(H%n**2)
            E = E + contact
        else
            E = E + dV*0.5_wp*gcont*sum(H%n**2)
        end if

        !beyound mean field contact potential
        if (present(contact_ext)) then
            contact_ext = dV*0.4_wp*gLHY*sum(H%n**(2.5_wp))
            E = E + contact_ext
        else
            E = E + dV*0.4_wp*gLHY*sum(H%n**(2.5_wp))
        end if

        !dipole dipole potential
        if (present(dipole)) then
            dipole = dV*0.5*sum(H%vdd*H%n)
            E = E + dipole
        else
            E = E + dV*0.5*sum(H%vdd*H%n)
        end if

        !self dipole-dipole potential of the left droplet
        if (present(dipole_inner_left)) then
            block
                integer :: half_x
                type(H_GPe) :: H_left

                half_x = size(H%n, 1)/2
                !this points to refactor needed
                !now quick and dirty, wrong abstraction level
                H_left%n = H%n(1:half_x, :, :)
                allocate (H_left%vdd, source=H%vdd(1:half_x, :, :))

                !grid dims not matching the density, in H
                !this though abuses the fact that grid dims is not used
                call V_dd(H_left, gr)
                dipole_inner_left = dV*0.5*sum(H_left%vdd*H_left%n)
            end block
        end if

        !self dipole-dipole potential of the right droplet
        if (present(dipole_inner_right)) then
            block
                integer :: half_x
                integer :: end_x
                type(H_GPe) :: H_right

                half_x = size(H%n, 1)/2
                end_x = size(H%n, 1)
                !this points to refactor needed
                !now quick and dirty, wrong abstraction level
                H_right%n = H%n(half_x:end_x, :, :)
                allocate (H_right%vdd, source=H%vdd(half_x:end_x, :, :))

                !grid dims not matching the density, in H
                !this though abuses the fact that grid dims is not used
                call V_dd(H_right, gr)
                dipole_inner_right = dV*0.5*sum(H_right%vdd*H_right%n)
            end block
        end if

    end subroutine energy_HGPe

    subroutine V_dd(H, gr)
        !!compute the dipole diple term of the
        !!extended Gross-Pitajevskii Hamiltonian
        type(H_GPe), intent(inout) :: H
        type(grid_params), intent(in) :: gr

        real(wp), allocatable :: phi(:, :, :)
        integer :: i, j, k

        allocate (phi, source=H%n)

        !find the boundary condition for the laplace's equation
        call vdd_boundary(phi, gr, H%n)
        !modification in place of phi. Sol to \Nabla^2 phi = H%n
        !with boundary conditions given by what's at the boundary of phi
        call overrelax_lapl3D(phi, H%n, gr%dr)

        do k = 2, size(phi, 3) - 1
        do j = 1, size(phi, 2)
        do i = 1, size(phi, 1)
            !central difference for the second derrivative
            !along the dipole axis (z)
            H%vdd(i, j, k) = (phi(i, j, k + 1) - 2*phi(i, j, k) + phi(i, j, k - 1))/gr%dr(3)**2
        end do
        end do
        end do

        block
            integer :: endz
            endz = size(phi, 3)

            do j = 1, size(phi, 2)
            do i = 1, size(phi, 1)
                !different formulas at the boundary
                H%vdd(i, j, 1) = (2._wp*phi(i, j, 1) - 5._wp*phi(i, j, 2) + &
                                  4._wp*phi(i, j, 3) - phi(i, j, 4))/gr%dr(3)**2

                H%vdd(i, j, endz) = (2._wp*phi(i, j, endz) - 5._wp*phi(i, j, endz - 1) + &
                                     4._wp*phi(i, j, endz - 2) - phi(i, j, endz - 3))/gr%dr(3)**2
            end do
            end do
        end block

        !add the term with Kroneker's delta
        H%vdd = H%vdd + one_third*H%n

        !correct scaling constant
        H%vdd = -cdd*H%vdd
    end subroutine V_dd

    subroutine overrelax_Lapl3D(arr, rhs, dr)
        !! Perform overrelaxation procedure for 3D Laplace equation
        !! This does not touch the boundary
        !! Whatever is at the boundary of the box is taken as a
        !! boundary condition
        real(wp), intent(inout) :: arr(:, :, :)
        !! Grid to be changed in place
        real(wp), intent(in) :: rhs(:, :, :)
        !! The right hand side of the laplace's equation to be solved
        real(wp), intent(in) :: dr(3)
        !! Cell sizes

        integer :: iter
        integer :: N_tot
        real(wp) :: initial_S
        real(wp) :: final_S(2)

        !TODO: figure out a smarter name for this variable
        real(wp) :: multip
        real(wp) :: dr2(3)

        !TODO: make this smarter. Possibly some convergence-checking criterion
        integer :: N_step = 300
        integer :: N_step2 = 10

        !TODO: make this more portable
        real(wp), parameter :: omega = 1.9_wp

        N_tot = size(arr, 1)*size(arr, 2)*size(arr, 3)
        multip = 0.5_wp/(1/dr(1)**2 + 1/dr(2)**2 + 1/dr(3)**2)
        dr2 = dr**2

        !initial action functional value
        !TODO: Verify that calc action indeed works correctly
        call calc_action(arr, initial_S)

        do
            !do the relaxation steps
            do iter = 1, N_step
                call step(arr)
            end do

            call calc_action(arr, final_S(1))
            do iter = 1, N_step2
                call step(arr)
            end do
            call calc_action(arr, final_S(2))

            if (abs(final_S(1) - final_S(2))/N_tot > 1e-12) then
                write (stderr, *) "The relaxation criterion was not met. Doing another ", N_step, " steps"
                write (stderr, *) "initial S: ", initial_S
                write (stderr, *) "final S diff: ", abs(final_S(1) - final_S(2))/N_tot
            else
                exit
            end if
        end do

    contains
        subroutine step(a)
            real(wp), intent(inout) :: a(:, :, :)
            integer :: i, j, k

            do k = 2, size(a, 3) - 1
            do j = 2, size(a, 2) - 1
            do i = 2, size(a, 1) - 1
                a(i, j, k) = (1 - omega)*a(i, j, k) + omega*multip*( &
                             (a(i - 1, j, k) + a(i + 1, j, k))/dr2(1) + &
                             (a(i, j - 1, k) + a(i, j + 1, k))/dr2(2) + &
                             (a(i, j, k - 1) + a(i, j, k + 1))/dr2(3) + &
                             rhs(i, j, k))
            end do
            end do
            end do
        end subroutine step

        pure subroutine calc_action(a, action)
            real(wp), intent(in) :: a(:, :, :)
            !!current approximation
            real(wp), intent(out) :: action
            !!action functional value
            integer :: i, j, k

            real(wp) :: mult(3)
            real(wp) :: vol
            vol = dr(1)*dr(2)*dr(3)
            mult(1) = dr(2)*dr(3)/dr(1)
            mult(2) = dr(1)*dr(3)/dr(2)
            mult(3) = dr(1)*dr(2)/dr(3)

            action = 0
            do k = 2, size(a, 3) - 1
            do j = 2, size(a, 2) - 1
            do i = 2, size(a, 1) - 1
                action = action + 0.125_wp*( &
                         mult(1)*(a(i + 1, j, k) - a(i - 1, j, k))**2 + &
                         mult(2)*(a(i, j + 1, k) - a(i, j - 1, k))**2 + &
                         mult(3)*(a(i, j, k + 1) - a(i, j, k - 1))**2 &
                         ) + rhs(i, j, k)*a(i, j, k)*vol
            end do
            end do
            end do
        end subroutine calc_action
    end subroutine overrelax_Lapl3D

    subroutine init_HGPe(H, gr, sys, V_ex)
        class(H_GPe), intent(out) :: H
        type(grid_params), intent(in) :: gr
        type(system), intent(in) :: sys
        class(real_functor), intent(in) :: V_ex

        integer :: i, j, k
        real(wp) :: r(3)

        allocate (H%vdd(gr%dims(1), gr%dims(2), gr%dims(3)))
        allocate (H%V_ext(gr%dims(1), gr%dims(2), gr%dims(3)))
        allocate (H%n(gr%dims(1), gr%dims(2), gr%dims(3)))

        !initialize the external potential
        do i = 1, gr%dims(3)
            r(3) = gr%blc(3) + i*gr%dr(3)
            do j = 1, gr%dims(2)
                r(2) = gr%blc(2) + j*gr%dr(2)
                do k = 1, gr%dims(1)
                    r(1) = gr%blc(1) + k*gr%dr(1)
                    call V_ex%eval(r, H%V_ext(k, j, i))
                end do
            end do
        end do

        !initialize the density
        H%n = abs(sys%psi)**2
    end subroutine init_HGPe

end module hamiltonian
