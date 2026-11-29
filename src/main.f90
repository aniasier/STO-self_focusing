PROGRAM MAIN
    USE CONSTANTS
    USE INDATA
    USE Poisson_Solver
    USE DIELECTRIC 
    USE UTILS
    USE WRITERS
    USE SCHRODINGER
    IMPLICIT NONE
    REAL*8 :: eps_0
    REAL*8, ALLOCATABLE :: charge_trapped(:)
    REAL*8, ALLOCATABLE :: potential_z(:) ! potential calculated on the dense grid for epsilon calculation
    REAL*8, ALLOCATABLE :: potential_z_3d(:) ! interpolates on the coarse grid
    REAL*8, ALLOCATABLE :: electric_field(:) ! electric field calculated on the dense grid for the epsilon calculations
    REAL*8, ALLOCATABLE :: electric_field_temp(:) ! interpolated electric field for updating epsilon
    REAL*8, ALLOCATABLE :: epsilon(:, :, :)
    REAL*8, ALLOCATABLE :: potential(:, :, :)
    REAL*8, ALLOCATABLE :: potential_new(:, :, :)
    REAL*8, ALLOCATABLE :: potential_eps0(:, :, :)
    REAL*8, ALLOCATABLE :: potential_temp(:, :, :)
    REAL*8, ALLOCATABLE :: density(:, :, :)
    REAL*8, ALLOCATABLE :: init_psi(:,:,:)
    REAL*8, ALLOCATABLE :: final_psi(:,:,:)
    REAL*8 :: x0, y0, z0 ! gauss centering
    INTEGER*4 :: i, j, k, iter
    REAL*8 :: beta
    REAL*8 :: energy, energy_old, eps_local
    CHARACTER(LEN=50) :: filename
    integer :: clock_start, clock_end, clock_rate
    real*8 :: elapsed_time
    call system_clock(clock_start, clock_rate)
    beta = 0.5d0
    eps_0=100 ! <- do wzoru na permittivity wyraz wolny
    ! thickness=12.0*fnm2au
    CALL GET_INDATA("./data/input.nml")

    ALLOCATE(charge_trapped(nz_1d))
    ALLOCATE(electric_field(nz_1d))
    ALLOCATE(electric_field_temp(nz_3d))
    ! ALLOCATE(electric_field_new(nz))
    ALLOCATE(potential_z(nz_1d))
    ALLOCATE(potential_z_3d(nz_3d))
    ALLOCATE(epsilon(nx, ny,nz_3d))
    ALLOCATE(potential(nx, ny,nz_3d))
    ALLOCATE(potential_new(nx, ny,nz_3d))
    ALLOCATE(potential_eps0(nx, ny,nz_3d))
    ALLOCATE(potential_temp(nx, ny,nz_3d))
    ALLOCATE(density(nx, ny,nz_3d))
    ALLOCATE(init_psi(nx, ny, nz_3d))
    ALLOCATE(final_psi(nx, ny, nz_3d))
    
    potential_eps0(:,:,:) =0.0d0
    potential_temp(:,:,:) =0.0d0
    potential_new(:,:,:) =0.0d0
    potential(:,:,:) =0.0d0

    x0 = (nx-1)*dx/2.0d0
    y0 = (ny-1)*dx/2.0d0
    z0 = (z0_indx)*dz_3d
    ! stage 1: z direction
    CALL POISSON_ZDIRECTION_INIT(n0_trapped, L_trapped, eps_0, nz_1d, dz_1d, charge_trapped, electric_field, potential_z)
    potential_z = potential_z-maxval(potential_z)
    CALL WRITE_FUNCTION(-potential_z, nz_1d, dz_1d, './data/potential_z_check_1d.dat')
    CALL INTERPOLATE_1D(-potential_z, nz_1d, dz_1d, potential_z_3d, nz_3d, dz_3d)
    CALL GET_INIT_PSI(init_psi, Nx, Ny, Nz_3d, x0, y0, z0, sigma, dx, dz_3d)
    CALL GET_DENSITY(density, init_psi, nx, ny, nz_3d)
    CALL WRITE_DENSITY_2D_XY(density, nx, ny, nz_3d, dx,dz_3d, './data/density_init.dat')
    CALL WRITE_DENSITY_CROSS_SECTION(density, Nx, Ny, Nz_3d, dz_3d, './data/density_init_crossection_z.dat')
    CALL WRITE_DENSITY_CROSS_SECTION_X(density, Nx, Ny, Nz_3d, dx, z0_indx, './data/density_init_crossection_x.dat')
    CALL WRITE_DENSITY_CROSS_SECTION_Y(density, Nx, Ny, Nz_3d, dx, z0_indx, './data/density_init_crossection_y.dat')
    ! stage 2: dielectric
    CALL Poisson(potential_temp, -density, 100.0d0, alfa, Nx, Ny, Nz_3d, dx, dz_3d, tol, MAX_ITER)
    CALL WRITE_POTENTIAL_2D_XY_SLICE(potential_temp, Nx, Ny, Nz_3D, dx, dz_3D, z0_indx, './data/potential_temp.dat')
    CALL INTERPOLATE_1D(electric_field, Nz_1d, dz_1d, electric_field_temp, Nz_3D, dz_3D)
    CALL UPDATE_EPSILON_3D(potential_temp, electric_field_temp, eps_0, Nx, Ny, Nz_3d, dx, dz_3d, epsilon, 1.0d0)
    CALL WRITE_FUNCTION(epsilon(1,1,:), nz_3d, dz_3d, './data/epsilon_check_3d_start.dat')
    CALL WRITE_FUNCTION(epsilon(-1,-1,:), nz_3d, dz_3d, './data/epsilon_check_3d_end.dat')
    ! stage 3: poisson in 3d with changing dielectric function
    energy_old = 1.d99
    eps_local = epsilon(ceiling((nx-1)/2.0d0), ceiling((ny-1)/2.0d0), z0_indx)
    
    DO iter = 1, MAX_ITER_SCF
        potential_new(:,:,:)  = 0.0d0
        potential_eps0(:,:,:) = 0.0d0
        CALL Poisson_epsilon_no_charge(potential_new, -density, epsilon, alfa, nx, ny, nz_3d, dx, dz_3d, tol, MAX_ITER)
        CALL WRITE_POTENTIAL_2D_XY_SLICE(potential_new, nx, ny, nz_3d, dx, dz_3d, z0_indx, './data/potential_new_epsilon_z0.dat')
        CALL WRITE_POTENTIAL_2D_XZ_SLICE(potential_new, nx, ny, nz_3d, dx, dz_3d, ceiling((ny-1)/2.0d0), &
        './data/potential_new_epsilon_y0.dat')
        CALL WRITE_POTENTIAL_2D_YZ_SLICE(potential_new, nx, ny, nz_3d, dx, dz_3d, ceiling((nx-1)/2.0d0), &
        './data/potential_new_epsilon_x0.dat')

        eps_local = epsilon(ceiling((nx-1)/2.0d0), ceiling((ny-1)/2.0d0), z0_indx)  
        ! stage 4: poisson with epsilon NOT changing
        potential_eps0(:,:,:) = 0.0d0
        CALL Poisson(potential_eps0, -density, eps_local, alfa, Nx, Ny, Nz_3d, dx, dz_3d, tol, MAX_ITER)
        CALL WRITE_POTENTIAL_2D_XY_SLICE(potential_eps0, nx, ny, nz_3d, dx, dz_3d, z0_indx, './data/potential_no_epsilon_z0.dat')
        CALL WRITE_POTENTIAL_2D_XZ_SLICE(potential_eps0, nx, ny, nz_3d, dx, dz_3d, ceiling((ny-1)/2.0d0), &
        './data/potential_no_epsilon_y0.dat')
        CALL WRITE_POTENTIAL_2D_YZ_SLICE(potential_eps0, nx, ny, nz_3d, dx, dz_3d, ceiling((nx-1)/2.0d0), &
        './data/potential_no_epsilon_x0.dat')
        
        DO k=1, Nz_3d
            DO j=1, Ny
                DO i=1, Nx
                    potential(i,j,k)=(potential_new(i,j,k)-potential_eps0(i,j,k))!+potential_z_3d(k)
                END DO
            END DO
        END DO

        CALL WRITE_POTENTIAL_2D_XY_SLICE(potential, nx, ny, nz_3d, dx, dz_3d, z0_indx, './data/potential_diff_z0.dat')
        CALL WRITE_POTENTIAL_2D_XZ_SLICE(potential, nx, ny, nz_3d, dx, dz_3d, ceiling((ny-1)/2.0d0), &
        './data/potential_diff_y0.dat')
        CALL WRITE_POTENTIAL_2D_YZ_SLICE(potential, nx, ny, nz_3d, dx, dz_3d, ceiling((nx-1)/2.0d0), &
        './data/potential_diff_x0.dat')
        STOP

        
        CALL IMAGINARY_TIME(potential, Nx, Ny, Nz_3d, dx, dz_3d, dt, MAX_TIME, m1, m2, init_psi, final_psi, energy, tol)
        CALL GET_DENSITY(density, final_psi, nx, ny, nz_3d)
        PRINT *, "DEBUG iter:", iter, "Integral of density:", sum(density)*dx*dx*dz_3d
        PRINT *, "DEBUG iter:", iter, "Max density:", maxval(density)
        CALL UPDATE_EPSILON_3D(potential_new, electric_field, eps_0, Nx, Ny, Nz_3d, dx, dz_3d, epsilon, 0.3d0)
        ! WRITE(filename, '(A,I0,A)') './data/density3D_', iter, '.dat'
        ! CALL WRITE_DENSITY_2D_XY(density, Nx, Ny, Nz_3d, dx, dz_3d, filename)

        ! WRITE(filename, '(A,I0,A)') './data/density_final_slice_', iter, '.dat'
        ! CALL WRITE_POTENTIAL_2D_XY_SLICE(density, nx, ny, nz_3d, dx, dz_3d, z0_indx, filename)

        ! WRITE(filename, '(A,I0,A)') './data/density_final_crossection_', iter, '.dat'
        ! CALL WRITE_DENSITY_CROSS_SECTION(density, Nx, Ny, Nz_3d, dz_3d, filename)

        ! WRITE(filename, '(A,I0,A)') './data/density_final_crossection_x_', iter, '.dat'
        ! CALL WRITE_DENSITY_CROSS_SECTION_X(density, Nx, Ny, Nz_3d, dx, z0_indx, filename)

        ! WRITE(filename, '(A,I0,A)') './data/density_final_crossection_y_', iter, '.dat'
        ! CALL WRITE_DENSITY_CROSS_SECTION_Y(density, Nx, Ny, Nz_3d, dx, z0_indx, filename)
        if (abs(energy-energy_old) < tol_scf) then
                print*, "Converged after", iter, "iterations"
                exit
            endif
        energy_old = energy
        init_psi=final_psi
        
        ! CALL POISSON_ZDIRECTION_PLUS_POTENTIAL(n0_trapped, L_trapped, eps_0,  nz_1D, nx, ny, dz_1D, dx, charge_trapped, &
        ! electric_field, density, nz_3d, dz_3D, potential_z, x0, y0)
        ! potential_z = beta*potential_z_new + (1.d0-beta)*potential_z_old
        ! CALL GET_EPSILON(potential_z, eps_0, nx, ny, nz_1d, dz_1d, nz_3d, dz_3d, epsilon)
    END DO
    CALL WRITE_POTENTIAL_2D_XY(potential, nx, ny, nz_3d, dx, dz_3d, './data/potential_final.dat')
    ! CALL WRITE_POTENTIAL_2D_XY_SLICE(potential, nx, ny, nz, dx, dz, z0_indx, './data/potential_final_slice.dat')
    CALL WRITE_POTENTIAL_CROSS_SECTION(potential, Nx, Ny, Nz_3d, dz_3d, './data/potential_final_crossection.dat')
    CALL WRITE_POTENTIAL_CROSS_SECTION_X(potential, Nx, Ny, Nz_3d, dx, z0_indx, './data/potential_final_crossection_x.dat')
    CALL WRITE_POTENTIAL_CROSS_SECTION_Y(potential, Nx, Ny, Nz_3d, dx, z0_indx, './data/potential_final_crossection_y.dat')

    CALL WRITE_DENSITY_2D_XY(density, Nx, Ny, Nz_3d, dx, dz_3d, './data/density_final.dat')
    ! CALL WRITE_DENSITY_2D_XY_SLICE(density, nx, ny, nz, dx, dz, z0_indx, './data/density_final_slice.dat')
    CALL WRITE_DENSITY_CROSS_SECTION(density, Nx, Ny, Nz_3d, dz_3d, './data/density_final_crossection.dat')
    CALL WRITE_DENSITY_CROSS_SECTION_X(density, Nx, Ny, Nz_3d, dx, z0_indx, './data/density_final_crossection_x.dat')
    CALL WRITE_DENSITY_CROSS_SECTION_Y(density, Nx, Ny, Nz_3d, dx, z0_indx, './data/density_final_crossection_y.dat')


    PRINT*, "ENERGY (meV):", energy/feV2au*1e3
    call system_clock(clock_end)
    elapsed_time = real(clock_end-clock_start,8)/real(clock_rate,8)
    print *, "Time [s] =", elapsed_time


    DEALLOCATE(charge_trapped)
    DEALLOCATE(electric_field)
    DEALLOCATE(electric_field_temp)
    ! DEALLOCATE(electric_field_new)
    DEALLOCATE(potential_z)
    DEALLOCATE(potential_z_3d)
    DEALLOCATE(epsilon)
    DEALLOCATE(potential)
    DEALLOCATE(potential_new)
    DEALLOCATE(potential_eps0)
    DEALLOCATE(density)
    DEALLOCATE(init_psi)
    DEALLOCATE(final_psi)

END PROGRAM MAIN