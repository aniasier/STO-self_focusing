MODULE SCHRODINGER
    USE UTILS
    USE CONSTANTS
    IMPLICIT NONE
    CONTAINS

    SUBROUTINE IMAGINARY_TIME(potential, Nx, Ny, Nz, dx, dz, dt, MAX_TIME, m1, m2, init_psi, final_psi, final_energy, tol)
        IMPLICIT NONE
        REAL*8, INTENT(IN) :: potential(:,:,:)
        REAL*8, INTENT(IN) :: init_psi(:,:,:)
        REAL*8, INTENT(OUT) :: final_psi(Nx,Ny,Nz)
        REAL*8, INTENT(OUT) :: final_energy
        REAL*8, INTENT(IN) :: dx, dz, m1, m2, dt, tol
        INTEGER*4, INTENT(IN) :: Nx, Ny, Nz, MAX_TIME
        REAL*8, ALLOCATABLE :: psi(:,:,:)
        REAL*8, ALLOCATABLE :: psi_new(:,:,:)
        REAL*8, ALLOCATABLE :: ham(:,:,:)
        INTEGER*4 :: i,j,k, iter
        REAL*8 :: energy, energy_old, norm
        REAL*8 :: kinetic_energy, potential_energy
        REAL*8 :: ham_temp

        energy = 0.0d0
        kinetic_energy = 0.0d0
        potential_energy = 0.0d0
        print *, "Potential max (Ha):", maxval(potential)
        print *, "Potential min (Ha):", minval(potential)

        ! print*, "dt (au) =", dt
        ! print*, "dx (au) =", dx
        ! print*, "stability limit =", 1.0d0/(2.0d0*(3.0d0/(m1*dx**2)))
        if (dt > m1/(2.d0*(2.d0/dx**2 + 1.d0/dz**2))) then
            print*, "WARNING: dt too large, will blow up"
            stop
        endif

        ALLOCATE(psi(Nx, Ny, Nz))
        ALLOCATE(psi_new(Nx, Ny, Nz))
        ALLOCATE(ham(Nx, Ny, Nz))
        ham(:,:,:) = 0.0d0
        psi = init_psi
       
        energy_old = 1.d99
        ! tol = 1.d-6
        DO iter =1, MAX_TIME
            ham(:,:,:) = 0.0d0
            !!$omp parallel do collapse(3) schedule(static)
            DO k=2, Nz-1
                DO  j=2, Ny-1
                    DO i=2, Nx-1
                        ham(i,j,k) = -1/(2.0d0*m1)*(( psi(i+1,j,k)+psi(i-1,j,k) + psi(i,j+1,k)+psi(i,j-1,k)-&
                        4.d0*psi(i,j,k))/(dx**2) + (psi(i,j,k+1)+psi(i,j,k-1) - 2.d0*psi(i,j,k) )/dz**2) &
                        + potential(i,j,k) * psi(i,j,k)
                    END DO
                END DO
            END DO
            !!$omp end parallel do
            psi_new = psi - dt*ham
            norm = 0.d0
            psi_new(1,:,:)  = 0.d0
            psi_new(Nx,:,:) = 0.d0
            psi_new(:,1,:)  = 0.d0
            psi_new(:,Ny,:) = 0.d0
            psi_new(:,:,1)  = 0.d0
            psi_new(:,:,Nz) = 0.d0
            energy = 0.d0
            ham(:,:,:) = 0.0d0

            do k=1,Nz
                do j=1,Ny
                    do i=1,Nx
                    norm = norm + (psi_new(i,j,k))**2
                    end do
                end do
            end do

            ! print*, "norm =", norm
            norm = sqrt(norm*dx*dx*dz)

            psi_new = psi_new/norm
            ! psi_new = psi_new / norm

            DO k=2, Nz-1
                DO  j=2, Ny-1
                    DO i=2, Nx-1
                        ham_temp = -1/(2.0d0*m1)*((psi_new(i+1,j,k)+psi_new(i-1,j,k) + psi_new(i,j+1,k)+psi_new(i,j-1,k)-&
                        4.d0*psi_new(i,j,k))/(dx**2) + (psi_new(i,j,k+1)+psi_new(i,j,k-1) - 2.d0*psi_new(i,j,k) )/dz**2) &
                        + potential(i,j,k) * psi_new(i,j,k)
                        energy = energy + psi_new(i,j,k)*ham_temp
                    END DO
                END DO
            END DO


            energy = energy*dx*dx*dz
            if (abs((energy-energy_old)/feV2au) < tol) then
                print*, "Schrodinger converged after", iter, "iterations"
                print*, "Total energy (meV): ", energy/feV2au*1e3
                final_psi = psi_new
                final_energy = energy
                exit
            endif
            if (iter == MAX_TIME) then
                print *, "Warning: Schrodinger solver reached MAX_ITER without convergence. (max error)",&
                 abs(energy-energy_old)/feV2au
                 print*, "Total energy (meV): ", energy/feV2au*1e3
                 STOP
            end if
            energy_old = energy
            psi = psi_new
            ! PRINT*, "Iteration:", iter, "Energy:", energy/feV2au
        END DO
        final_psi = psi
        final_energy = energy
    END SUBROUTINE



    SUBROUTINE IMAGINARY_TIME_opt(potential, Nx, Ny, Nz, dx, dz, dt, MAX_TIME, m1, m2, init_psi, final_psi, final_energy, tol)
    IMPLICIT NONE
    INTEGER, INTENT(IN)  :: Nx, Ny, Nz, MAX_TIME
    REAL*8,  INTENT(IN)  :: potential(Nx, Ny, Nz)
    REAL*8,  INTENT(IN)  :: init_psi(Nx, Ny, Nz)
    REAL*8,  INTENT(OUT) :: final_psi(Nx, Ny, Nz)
    REAL*8,  INTENT(OUT) :: final_energy
    REAL*8,  INTENT(IN)  :: dx, dz, m1, m2, dt, tol

    REAL*8, ALLOCATABLE  :: psi(:,:,:), psi_new(:,:,:)
    INTEGER              :: i, j, k, iter
    REAL*8               :: energy, energy_old, norm, inv_norm
    REAL*8               :: kin_xy, kin_z, diag_coef, dV, h_psi
    REAL*8               :: res2, sigma_E, tol_eig

    print *, "Potential max (Ha):", maxval(potential)
    print *, "Potential min (Ha):", minval(potential)

    if (dt > m1 / (2.0d0 * (2.0d0/dx**2 + 1.0d0/dz**2))) then
        print *, "WARNING: dt too large, will blow up"
        stop
    endif

    ! Stałe wyliczone raz przed pętlą
    dV        = dx * dx * dz
    kin_xy    = -1.0d0 / (2.0d0 * m1 * dx * dx)
    kin_z     = -1.0d0 / (2.0d0 * m1 * dz * dz)
    diag_coef = -4.0d0 * kin_xy - 2.0d0 * kin_z
    tol_eig = 1.0d-5

    ALLOCATE(psi(Nx, Ny, Nz))
    ALLOCATE(psi_new(Nx, Ny, Nz))

    ! Kopiowanie i wyzerowanie brzegów raz na początku
    psi_new(:,:,:) = 0.0d0
    DO k = 2, Nz - 1
        DO j = 2, Ny - 1
            DO i = 2, Nx - 1
                psi(i,j,k) = init_psi(i,j,k)
            END DO
        END DO
    END DO
    psi(1,:,:)  = 0.0d0; psi(Nx,:,:) = 0.0d0
    psi(:,1,:)  = 0.0d0; psi(:,Ny,:) = 0.0d0
    psi(:,:,1)  = 0.0d0; psi(:,:,Nz) = 0.0d0

    energy_old = 1.0d99

    DO iter = 1, MAX_TIME
        energy = 0.0d0
        norm   = 0.0d0
        res2   = 0.0d0

        ! 1. Jedna złączona pętla: liczy H*psi, energię stanu bieżącego, krok czasowy i normę
        !$omp parallel do collapse(2) reduction(+:energy, norm, res2) private(i, j, k, h_psi) schedule(static)
        DO k = 2, Nz - 1
            DO j = 2, Ny - 1
                DO i = 2, Nx - 1
                    h_psi = kin_xy * (psi(i+1,j,k) + psi(i-1,j,k) + psi(i,j+1,k) + psi(i,j-1,k)) &
                          + kin_z  * (psi(i,j,k+1) + psi(i,j,k-1)) &
                          + (diag_coef + potential(i,j,k)) * psi(i,j,k)

                    energy = energy + psi(i,j,k) * h_psi
                    if (iter > 2) then
                        res2 = res2 + (h_psi - energy_old * psi(i,j,k))**2
                    endif
                    psi_new(i,j,k) = psi(i,j,k) - dt * h_psi
                    norm = norm + psi_new(i,j,k)**2
                END DO
            END DO
        END DO
        !$omp end parallel do

        energy   = energy * dV
        inv_norm = 1.0d0 / sqrt(norm * dV)
        sigma_E  = sqrt(res2 * dV) / feV2au


        ! 2. Normalizacja i przepisanie psi_new -> psi (tylko wnętrze, brzegi pozostają zerowe)
        !$omp parallel do collapse(2) private(i, j, k) schedule(static)
        DO k = 2, Nz - 1
            DO j = 2, Ny - 1
                DO i = 2, Nx - 1
                    psi(i,j,k) = psi_new(i,j,k) * inv_norm
                END DO
            END DO
        END DO
        !$omp end parallel do
        if (mod(iter, 10000) == 0) then
            print *, "iter:", iter, "sigma_E (eV):", sigma_E, "E (meV):", energy / feV2au * 1.0d3
        endif

        if (iter > 10 .AND. sigma_E < tol_eig) then
            print *, "Schrodinger converged after", iter, "iterations, sigma_E (eV):", sigma_E
            print *, "Total energy (meV): ", energy / feV2au * 1.0d3
            exit
        endif

        if (iter == MAX_TIME) then
            print *, "Warning: Schrodinger solver reached MAX_ITER without convergence. (max error)", &
                     abs(energy - energy_old) / feV2au
            print *, "Warning: Schrodinger reached MAX_TIME. sigma_E (eV):", sigma_E
            print *, "Total energy (meV): ", energy / feV2au * 1.0d3
        end if

        energy_old = energy
    END DO

    ! Przepisanie wyniku bez tablicy tymczasowej
    DO k = 1, Nz
        DO j = 1, Ny
            DO i = 1, Nx
                final_psi(i,j,k) = psi(i,j,k)
            END DO
        END DO
    END DO
    final_energy = energy

    DEALLOCATE(psi, psi_new)
END SUBROUTINE IMAGINARY_TIME_opt

END MODULE SCHRODINGER