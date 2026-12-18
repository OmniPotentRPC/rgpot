! MIT License
! Copyright 2023--present rgpot developers

!> Physics checks for the Lenosky gather kernel, run from pure Fortran so a
!! failure points at the kernel rather than the bindings.
!!
!! Checked: translational invariance of the energy, vanishing net force,
!! agreement between the analytic forces and a central difference of
!! the energy, and agreement between the strain derivative and a
!! fourth-order difference of the energy. The checks run on a rattled
!! diamond lattice, not the perfect
!! one: at equilibrium every force vanishes by symmetry and the difference
!! check compares zero against zero, which passes whatever the force
!! expression says. Off equilibrium it pins the gather rearrangement, since
!! a mis-attributed embedding or end-atom term breaks the difference check
!! even where the energy stays right.
program test_lenosky
   use rgpot_kinds, only: wp
   use rgpot_neighbors, only: neighbor_table_t
   use rgpot_lenosky, only: lenosky_params_t, lenosky_energy_forces
   implicit none

   integer, parameter :: n_side = 2
   integer, parameter :: natoms = 8*n_side**3
   real(wp), parameter :: lattice = 5.431_wp
   real(wp), parameter :: rattle = 0.08_wp
   real(wp), parameter :: tol_force = 1.0e-6_wp
   real(wp), parameter :: tol_sum = 1.0e-9_wp
   real(wp), parameter :: tol_shift = 1.0e-9_wp
   real(wp), parameter :: delta = 1.0e-5_wp

   type(lenosky_params_t) :: par
   type(neighbor_table_t) :: table
   real(wp) :: cell(3, 3), energy, shifted_energy
   real(wp), allocatable :: positions(:, :), forces(:, :), moved(:, :)
   real(wp) :: net(3), e_plus, e_minus, numeric, worst
   integer :: status, k, atom, comp
   character(len=:), allocatable :: errmsg
   logical :: failed

   failed = .false.

   call diamond_lattice(n_side, lattice, positions, cell)
   call displace(positions, rattle)
   allocate (forces(3, natoms), moved(3, natoms))

   call lenosky_energy_forces(positions, cell, par, table, energy, forces, &
                              status, errmsg)
   call require(status == 0, "energy/force evaluation failed", failed)

   ! Net force on a periodic cell vanishes.
   net = sum(forces, dim=2)
   call require(maxval(abs(net)) < tol_sum, "net force is not zero", failed)

   ! Rigid translation leaves the energy untouched.
   moved = positions + 0.37_wp
   call lenosky_energy_forces(moved, cell, par, table, shifted_energy, forces, &
                              status, errmsg)
   call require(status == 0, "translated evaluation failed", failed)
   call require(abs(shifted_energy - energy) < tol_shift, &
                "energy is not translation invariant", failed)

   ! Analytic forces agree with a central difference of the energy.
   worst = 0.0_wp
   do k = 1, 12
      atom = 1 + mod(7*k, natoms)
      comp = 1 + mod(k, 3)

      moved = positions
      moved(comp, atom) = moved(comp, atom) + delta
      call lenosky_energy_forces(moved, cell, par, table, e_plus, forces, &
                                 status, errmsg)
      moved(comp, atom) = moved(comp, atom) - 2.0_wp*delta
      call lenosky_energy_forces(moved, cell, par, table, e_minus, forces, &
                                 status, errmsg)

      numeric = -(e_plus - e_minus)/(2.0_wp*delta)

      call lenosky_energy_forces(positions, cell, par, table, energy, forces, &
                                 status, errmsg)
      worst = max(worst, abs(numeric - forces(comp, atom)))
   end do
   call require(worst < tol_force, "forces disagree with finite differences", &
                failed)

   ! The strain argument must not move the energy or the forces, and its
   ! six entries must match a fourth-order difference of the energy on a
   ! sheared cell, where the off-diagonal stress is not zero by symmetry.
   block
      real(wp), allocatable :: forces_s(:, :)
      real(wp) :: box0(3, 3), strain(6)
      real(wp) :: energy_s, e1, e2, e3, e4, numeric, worst_strain, force_delta
      real(wp) :: step
      integer :: row, col, v
      integer :: voigt_row(6), voigt_col(6)

      voigt_row = [1, 2, 3, 2, 1, 1]
      voigt_col = [1, 2, 3, 3, 3, 2]
      step = 2.0e-5_wp
      allocate (forces_s(3, natoms))

      call lenosky_energy_forces(positions, cell, par, table, energy_s, &
                                 forces_s, status, errmsg, strain)
      call require(status == 0, "strain evaluation failed", failed)
      force_delta = maxval(abs(forces_s - forces))
      call require(energy_s == energy, "strain call changes the energy", failed)
      call require(force_delta == 0.0_wp, "strain call changes the forces", &
                   failed)

      box0 = cell
      box0(1, 2) = 0.12_wp*cell(2, 2)
      box0(1, 3) = 0.05_wp*cell(3, 3)
      box0(2, 3) = -0.08_wp*cell(3, 3)
      call lenosky_energy_forces(positions, box0, par, table, energy_s, &
                                 forces_s, status, errmsg, strain)
      call require(status == 0, "sheared strain evaluation failed", failed)

      worst_strain = 0.0_wp
      do v = 1, 6
         row = voigt_row(v)
         col = voigt_col(v)
         call strained_energy(positions, box0, row, col, step, e1)
         call strained_energy(positions, box0, row, col, -step, e2)
         call strained_energy(positions, box0, row, col, 2.0_wp*step, e3)
         call strained_energy(positions, box0, row, col, -2.0_wp*step, e4)
         numeric = (8.0_wp*(e1 - e2) - (e3 - e4))/(12.0_wp*step)
         worst_strain = max(worst_strain, abs(numeric - strain(v)))
      end do
      call require(worst_strain < 5.0e-8_wp, &
                   "strain disagrees with finite differences", failed)
   end block

   call table%release()
   deallocate (positions, forces, moved)
   if (allocated(errmsg)) deallocate (errmsg)

   if (failed) then
      error stop "test_lenosky: failures above"
   end if
   print *, "test_lenosky: ok, worst force deviation ", worst

contains

   !> Diamond-cubic lattice, `n_side` conventional cells per direction.
   subroutine diamond_lattice(cells, a, pos, box)
      integer, intent(in) :: cells
      real(wp), intent(in) :: a
      real(wp), allocatable, intent(out) :: pos(:, :)
      real(wp), intent(out) :: box(3, 3)

      real(wp), parameter :: basis(3, 8) = reshape([ &
                                           0.00_wp, 0.00_wp, 0.00_wp, &
                                           0.00_wp, 0.50_wp, 0.50_wp, &
                                           0.50_wp, 0.00_wp, 0.50_wp, &
                                           0.50_wp, 0.50_wp, 0.00_wp, &
                                           0.25_wp, 0.25_wp, 0.25_wp, &
                                           0.25_wp, 0.75_wp, 0.75_wp, &
                                           0.75_wp, 0.25_wp, 0.75_wp, &
                                           0.75_wp, 0.75_wp, 0.25_wp], [3, 8])
      integer :: ix, iy, iz, b, m

      allocate (pos(3, 8*cells**3))
      box = 0.0_wp
      box(1, 1) = a*real(cells, wp)
      box(2, 2) = a*real(cells, wp)
      box(3, 3) = a*real(cells, wp)

      m = 0
      do ix = 0, cells - 1
         do iy = 0, cells - 1
            do iz = 0, cells - 1
               do b = 1, 8
                  m = m + 1
                  pos(1, m) = a*(real(ix, wp) + basis(1, b))
                  pos(2, m) = a*(real(iy, wp) + basis(2, b))
                  pos(3, m) = a*(real(iz, wp) + basis(3, b))
               end do
            end do
         end do
      end do
   end subroutine diamond_lattice

   !> Push every atom off its lattice site by a fixed, reproducible pattern
   !! of amplitude `amp`, so no force vanishes by symmetry.
   subroutine displace(pos, amp)
      real(wp), intent(inout) :: pos(:, :)
      real(wp), intent(in) :: amp

      integer :: m, comp

      do m = 1, size(pos, 2)
         do comp = 1, 3
            pos(comp, m) = pos(comp, m) &
                           + amp*sin(real(7*m + 13*comp, wp))
         end do
      end do
   end subroutine displace

   !> Energy after the right strain that sends component `col` of every
   !! position and cell vector to itself plus `eps` times component `row`.
   subroutine strained_energy(pos0, box0, row, col, eps, result_energy)
      real(wp), intent(in) :: pos0(:, :), box0(3, 3), eps
      integer, intent(in) :: row, col
      real(wp), intent(out) :: result_energy

      real(wp), allocatable :: trial(:, :)
      real(wp) :: boxs(3, 3), ftmp(3, size(pos0, 2))
      integer :: atom_s, vec, eval_status
      character(len=:), allocatable :: eval_errmsg

      allocate (trial(3, size(pos0, 2)))
      trial = pos0
      boxs = box0
      do atom_s = 1, size(pos0, 2)
         trial(col, atom_s) = trial(col, atom_s) + eps*pos0(row, atom_s)
      end do
      do vec = 1, 3
         boxs(col, vec) = boxs(col, vec) + eps*box0(row, vec)
      end do
      call lenosky_energy_forces(trial, boxs, par, table, result_energy, ftmp, &
                                 eval_status, eval_errmsg)
      if (eval_status /= 0) result_energy = huge(result_energy)
   end subroutine strained_energy

   subroutine require(condition, what, failed_flag)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: what
      logical, intent(inout) :: failed_flag

      if (.not. condition) then
         print *, "FAIL: ", what
         failed_flag = .true.
      end if
   end subroutine require

end program test_lenosky
