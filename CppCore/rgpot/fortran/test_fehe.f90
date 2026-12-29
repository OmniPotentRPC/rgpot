! MIT License
! Copyright 2023--present rgpot developers

!> Physics checks for the Fe-He gather kernel, run from pure Fortran so a
!! failure points at the kernel rather than the bindings.
!!
!! Checked: translational invariance of the energy, vanishing net force,
!! agreement between the analytic forces and a central difference of the
!! energy, agreement between the analytic Cauchy stress and a
!! fourth-order strain difference on an orthorhombic cell and a
!! triclinic cell, and rejection of an atomic number the potential
!! does not cover.
!! The finite-difference check is the gate: an embedded-atom force splits
!! into a pair part and two embedding parts weighted by `dF/drho` at both
!! ends of the pair, and dropping either end leaves the energy correct.
!!
!! The cell is body-centred iron with two substitutional helium atoms on a
!! nearest-neighbour <111>/2 bond, which puts force into all three pair
!! channels and both density channels at once. Four cells a side keeps the
!! largest cutoff (5.4 A, He-He) below half the box edge (5.71 A), so each
!! pair enters the neighbour table exactly once per direction and the check
!! measures the potential rather than the sum over several images of a pair.
program test_fehe
   use rgpot_kinds, only: wp, ip
   use rgpot_neighbors, only: neighbor_table_t
   use rgpot_fehe, only: fehe_params_t, fehe_energy_forces
   implicit none

   integer, parameter :: n_side = 4
   integer, parameter :: natoms = 2*n_side**3
   real(wp), parameter :: lattice = 2.8553_wp

   !> Central differences of a cell energy near -500 eV carry roughly 1e-7
   !! eV/A of cancellation noise at this step, while a mis-attributed
   !! gather term costs 1e-3 eV/A or more.
   real(wp), parameter :: delta = 1.0e-5_wp
   real(wp), parameter :: tol_force = 5.0e-6_wp
   real(wp), parameter :: tol_sum = 1.0e-9_wp
   real(wp), parameter :: tol_energy = 1.0e-8_wp
   real(wp), parameter :: min_force = 1.0e-3_wp
   real(wp), parameter :: tol_stress = 5.0e-9_wp

   integer(ip), parameter :: z_fe = 26_ip
   integer(ip), parameter :: z_he = 2_ip

   !> Helium replaces the two sites of the first conventional cell.
   integer, parameter :: he_sites(2) = [1, 2]

   !> Probes: both helium atoms, four iron atoms inside the helium cutoffs
   !! (indices 3, 9, 33 and 43 are first or second neighbours of one of
   !! them), and three iron atoms that see helium through neither channel.
   integer, parameter :: probe_atom(15) = [ &
                         1, 1, 1, 2, 2, 2, 3, 3, 3, 9, 33, 43, 17, 65, 100]
   integer, parameter :: probe_comp(15) = [ &
                         1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3]

   type(fehe_params_t) :: par
   type(neighbor_table_t) :: table
   real(wp) :: cell(3, 3), energy, shifted_energy
   real(wp), allocatable :: positions(:, :), forces(:, :), analytic(:, :)
   real(wp), allocatable :: moved(:, :)
   integer(ip), allocatable :: atomic_numbers(:)
   real(wp) :: net(3), e_plus, e_minus, numeric, worst, worst_stress
   integer :: status, k, atom, comp
   character(len=:), allocatable :: errmsg
   logical :: failed

   failed = .false.
   worst = 0.0_wp
   worst_stress = 0.0_wp

   call bcc_lattice(n_side, lattice, positions, cell)
   allocate (forces(3, natoms), analytic(3, natoms), moved(3, natoms))
   allocate (atomic_numbers(natoms), source=z_fe)
   atomic_numbers(he_sites) = z_he

   call fehe_energy_forces(positions, atomic_numbers, cell, par, table, &
                           energy, analytic, status, errmsg)
   call require(status == 0, "energy/force evaluation failed", failed)

   ! A vacuous finite-difference check would pass on a zero force field.
   call require(maxval(abs(analytic)) > min_force, &
                "reference forces are too small to test", failed)

   ! Net force on a periodic cell vanishes.
   net = sum(analytic, dim=2)
   call require(maxval(abs(net)) < tol_sum, "net force is not zero", failed)

   ! Rigid translation leaves the energy untouched.
   moved = positions + 0.37_wp
   call fehe_energy_forces(moved, atomic_numbers, cell, par, table, &
                           shifted_energy, forces, status, errmsg)
   call require(status == 0, "translated evaluation failed", failed)
   call require(abs(shifted_energy - energy) < tol_energy, &
                "energy is not translation invariant", failed)

   ! Analytic forces agree with a central difference of the energy.
   worst = 0.0_wp
   do k = 1, size(probe_atom)
      atom = probe_atom(k)
      comp = probe_comp(k)

      moved = positions
      moved(comp, atom) = moved(comp, atom) + delta
      call fehe_energy_forces(moved, atomic_numbers, cell, par, table, &
                              e_plus, forces, status, errmsg)
      call require(status == 0, "forward displaced evaluation failed", failed)

      moved(comp, atom) = moved(comp, atom) - 2.0_wp*delta
      call fehe_energy_forces(moved, atomic_numbers, cell, par, table, &
                              e_minus, forces, status, errmsg)
      call require(status == 0, "backward displaced evaluation failed", failed)

      numeric = -(e_plus - e_minus)/(2.0_wp*delta)
      worst = max(worst, abs(numeric - analytic(comp, atom)))
   end do
   call require(worst < tol_force, "forces disagree with finite differences", &
                failed)

   ! Cauchy stress against a fourth-order difference of the energy.
   ! The orthorhombic cell stretches y and compresses z. The triclinic
   ! cell adds a shear on top of that. Both keep half the shortest edge
   ! above the 5.4 Angstrom cutoff.
   worst_stress = 0.0_wp
   call check_stress(positions, atomic_numbers, cell, par, table, .false., &
                     worst_stress, failed)
   call check_stress(positions, atomic_numbers, cell, par, table, .true., &
                     worst_stress, failed)

   ! An atomic number outside {26, 2} is a caller error, not a crash.
   atomic_numbers(natoms) = 14_ip
   call fehe_energy_forces(positions, atomic_numbers, cell, par, table, &
                           energy, forces, status, errmsg)
   call require(status /= 0, "unsupported atomic number was accepted", failed)
   call require(len(errmsg) > 0, "unsupported atomic number carries no message", failed)

   call table%release()
   deallocate (positions, forces, analytic, moved, atomic_numbers)
   if (allocated(errmsg)) deallocate (errmsg)

   print *, "test_fehe: worst force deviation ", worst
   print *, "test_fehe: worst stress deviation ", worst_stress
   if (failed) then
      error stop "test_fehe: failures above"
   end if
   print *, "test_fehe: ok"

contains

   !> Body-centred cubic lattice, `cells` conventional cells per direction.
   !! Site 1 is the corner of the first cell and site 2 its body centre, so
   !! substituting the first two atoms puts helium on a nearest-neighbour
   !! bond.
   subroutine bcc_lattice(cells, a, pos, box)
      integer, intent(in) :: cells
      real(wp), intent(in) :: a
      real(wp), allocatable, intent(out) :: pos(:, :)
      real(wp), intent(out) :: box(3, 3)

      real(wp), parameter :: basis(3, 2) = reshape([ &
                                           0.00_wp, 0.00_wp, 0.00_wp, &
                                           0.50_wp, 0.50_wp, 0.50_wp], [3, 2])
      integer :: ix, iy, iz, b, m

      allocate (pos(3, 2*cells**3))
      box = 0.0_wp
      box(1, 1) = a*real(cells, wp)
      box(2, 2) = a*real(cells, wp)
      box(3, 3) = a*real(cells, wp)

      m = 0
      do ix = 0, cells - 1
         do iy = 0, cells - 1
            do iz = 0, cells - 1
               do b = 1, 2
                  m = m + 1
                  pos(1, m) = a*(real(ix, wp) + basis(1, b))
                  pos(2, m) = a*(real(iy, wp) + basis(2, b))
                  pos(3, m) = a*(real(iz, wp) + basis(3, b))
               end do
            end do
         end do
      end do
   end subroutine bcc_lattice

   !> Absolute volume. Columns of `box` are the lattice vectors.
   pure function cell_volume(box) result(vol)
      real(wp), intent(in) :: box(3, 3)
      real(wp) :: vol

      vol = abs(box(1, 1)*(box(2, 2)*box(3, 3) - box(3, 2)*box(2, 3)) &
                - box(2, 1)*(box(1, 2)*box(3, 3) - box(3, 2)*box(1, 3)) &
                + box(3, 1)*(box(1, 2)*box(2, 3) - box(2, 2)*box(1, 3)))
   end function cell_volume

   !> y gains 0.03*x and z gains 0.02*x - 0.025*y, on positions and on
   !! every lattice vector, so the crystal stays periodic.
   subroutine shear_cell(pos, box)
      real(wp), intent(inout) :: pos(:, :), box(3, 3)

      real(wp) :: oldp(3, natoms), oldc(3)
      integer :: k

      oldp = pos
      pos(2, :) = oldp(2, :) + 0.03_wp*oldp(1, :)
      pos(3, :) = oldp(3, :) + 0.02_wp*oldp(1, :) - 0.025_wp*oldp(2, :)
      do k = 1, 3
         oldc = box(:, k)
         box(2, k) = oldc(2) + 0.03_wp*oldc(1)
         box(3, k) = oldc(3) + 0.02_wp*oldc(1) - 0.025_wp*oldc(2)
      end do
   end subroutine shear_cell

   !> Right strain of one Cartesian component: r -> r (I + eps e_row e_col).
   subroutine strained_copy(pos, box, row, col, eps, out_pos, out_box)
      real(wp), intent(in) :: pos(:, :), box(3, 3), eps
      integer, intent(in) :: row, col
      real(wp), intent(out) :: out_pos(:, :), out_box(3, 3)

      integer :: k

      out_pos = pos
      out_box = box
      out_pos(col, :) = out_pos(col, :) + eps*pos(row, :)
      do k = 1, 3
         out_box(col, k) = out_box(col, k) + eps*box(row, k)
      end do
   end subroutine strained_copy

   !> Compare the kernel stress with a fourth-order strain difference.
   !! `triclinic` shears the orthorhombic cell. `worst` keeps the largest
   !! absolute error seen so far.
   subroutine check_stress(base_pos, z, base_cell, params, table, triclinic, &
                           worst, failed_flag)
      real(wp), intent(in) :: base_pos(:, :)
      integer(ip), intent(in) :: z(:)
      real(wp), intent(in) :: base_cell(3, 3)
      type(fehe_params_t), intent(in) :: params
      type(neighbor_table_t), intent(inout) :: table
      logical, intent(in) :: triclinic
      real(wp), intent(inout) :: worst
      logical, intent(inout) :: failed_flag

      real(wp), parameter :: step = 2.0e-4_wp
      integer, parameter :: voigt_row(6) = [1, 2, 3, 2, 1, 1]
      integer, parameter :: voigt_col(6) = [1, 2, 3, 3, 3, 2]

      real(wp) :: pos(3, natoms), box(3, 3)
      real(wp) :: trial_pos(3, natoms), trial_box(3, 3)
      real(wp) :: energy, bare_energy, e_plus, e_minus, e_plus2, e_minus2
      real(wp) :: strain(6), bare_forces(3, natoms), forces(3, natoms)
      real(wp) :: vol, fd, err
      integer :: status, c, row, col
      character(len=:), allocatable :: errmsg

      pos = base_pos
      box = base_cell
      pos(2, :) = pos(2, :)*1.05_wp
      pos(3, :) = pos(3, :)*0.96_wp
      box(2, :) = box(2, :)*1.05_wp
      box(3, :) = box(3, :)*0.96_wp
      if (triclinic) call shear_cell(pos, box)

      call fehe_energy_forces(pos, z, box, params, table, energy, forces, &
                              status, errmsg, strain)
      call require(status == 0, "strain evaluation failed", failed_flag)
      call fehe_energy_forces(pos, z, box, params, table, bare_energy, &
                              bare_forces, status, errmsg)
      call require(status == 0, "force-only evaluation failed", failed_flag)
      ! Exact real equality is intended (-Wcompare-reals): the strain
      ! branch must leave energy and forces bit-identical.
      call require(energy == bare_energy, "strain call changed the energy", &
                   failed_flag)
      call require(all(forces == bare_forces), &
                   "strain call changed the forces", failed_flag)

      vol = cell_volume(box)
      call require(vol > 0.0_wp, "cell volume is not positive", failed_flag)

      do c = 1, 6
         row = voigt_row(c)
         col = voigt_col(c)
         call strained_copy(pos, box, row, col, step, trial_pos, trial_box)
         call fehe_energy_forces(trial_pos, z, trial_box, params, table, &
                                 e_plus, bare_forces, status, errmsg)
         call require(status == 0, "forward strain evaluation failed", &
                      failed_flag)
         call strained_copy(pos, box, row, col, -step, trial_pos, trial_box)
         call fehe_energy_forces(trial_pos, z, trial_box, params, table, &
                                 e_minus, bare_forces, status, errmsg)
         call require(status == 0, "backward strain evaluation failed", &
                      failed_flag)
         call strained_copy(pos, box, row, col, 2.0_wp*step, trial_pos, &
                            trial_box)
         call fehe_energy_forces(trial_pos, z, trial_box, params, table, &
                                 e_plus2, bare_forces, status, errmsg)
         call require(status == 0, "forward double-step evaluation failed", &
                      failed_flag)
         call strained_copy(pos, box, row, col, -2.0_wp*step, trial_pos, &
                            trial_box)
         call fehe_energy_forces(trial_pos, z, trial_box, params, table, &
                                 e_minus2, bare_forces, status, errmsg)
         call require(status == 0, "backward double-step evaluation failed", &
                      failed_flag)
         fd = (8.0_wp*(e_plus - e_minus) - (e_plus2 - e_minus2)) &
              /(12.0_wp*step*vol)
         err = abs(strain(c)/vol - fd)
         if (err > worst) worst = err
         call require(err <= tol_stress, &
                      "stress disagrees with a strain difference", failed_flag)
      end do
   end subroutine check_stress

   subroutine require(condition, what, failed_flag)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: what
      logical, intent(inout) :: failed_flag

      if (.not. condition) then
         print *, "FAIL: ", what
         failed_flag = .true.
      end if
   end subroutine require

end program test_fehe
