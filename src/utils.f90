MODULE UTILS
    USE CONSTANTS
    IMPLICIT NONE
    CONTAINS

    function initial_psi(x,y,z,x0,y0,z0,sigma) result(val)
        implicit none

        double precision, intent(in) :: x, y, z, x0, y0, z0, sigma
        double precision :: val

        val = 1.0d0 / ((2.0d0*pi)**(3.0d0/2.0d0) * sigma**3) * &
        exp(-((x-x0)**2 + (y-y0)**2 + (z-z0)**2) / (2.0d0*sigma**2))

    end function initial_psi

    function initial_psi_v2(x,y,z,x0,y0,z0,sigma_x,sigma_y,sigma_z) result(val)
        implicit none

        double precision, intent(in) :: x, y, z
        double precision, intent(in) :: x0, y0, z0
        double precision, intent(in) :: sigma_x, sigma_y, sigma_z
        double precision :: val

        val = 1.0d0 / ((2.0d0*pi)**(3.0d0/2.0d0) * &
            sigma_x*sigma_y*sigma_z) * &
            exp(-((x-x0)**2/(2.0d0*sigma_x**2) + &
                    (y-y0)**2/(2.0d0*sigma_y**2) + &
                    (z-z0)**2/(2.0d0*sigma_z**2)))

    end function initial_psi_v2

    SUBROUTINE GET_DENSITY(density, psi, Nx, Ny, Nz)
        IMPLICIT NONE
        INTEGER*4, INTENT(IN) ::Nx, Ny, Nz
        REAL*8, INTENT(IN) :: psi(:,:,:)
        REAL*8, INTENT(OUT) ::density(Nx, Ny, Nz)
        INTEGER*4 :: i, j, k

        !!!!! inital electron concentration
        do k = 1, Nz
        do j = 1, Ny
            do i = 1, Nx         
                density(i,j,k) = abs(psi(i,j,k))**2
            enddo
        enddo
        enddo

    END SUBROUTINE GET_DENSITY

    SUBROUTINE GET_NORM(density, Nx, Ny, Nz, dx, dz, norm)
        IMPLICIT NONE
        REAL*8, INTENT(IN) :: density(:,:,:)
        REAL*8, INTENT(IN) :: dx, dz
        INTEGER*4, INTENT(IN) :: Nx, Ny, Nz
        REAL*8, INTENT(OUT) :: norm
        INTEGER*4 :: i,j,k
        norm = 0.d0
        do i=1,Nx
            do j=1,Ny
                do k=1,Nz
                    norm = norm + density(i,j,k)
                enddo
            enddo
        enddo

        norm = norm * dx * dx * dz

    END SUBROUTINE GET_NORM

    SUBROUTINE GET_CHARGE_TRAPPED3D(charge_trapped_1d, &
                                    nx, ny, &
                                    nz_1d, dz_1d, &
                                    nz_3d, dz_3d, &
                                    charge_trapped3D)

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: nx, ny
        INTEGER, INTENT(IN) :: nz_1d, nz_3d

        REAL*8, INTENT(IN) :: dz_1d, dz_3d
        REAL*8, INTENT(IN) :: charge_trapped_1d(nz_1d)

        REAL*8, INTENT(OUT) :: charge_trapped3D(nx, ny, nz_3d)

        REAL*8 :: charge_trapped_3d(nz_3d)
        INTEGER :: i, j, k

        !---------------------------------------------------------
        ! 1. Interpolacja ładunku z siatki 1D na siatkę 3D (w osi Z)
        !---------------------------------------------------------
        CALL INTERPOLATE_1D(charge_trapped_1d, nz_1d, dz_1d, &
                            charge_trapped_3d, nz_3d, dz_3d)

        !---------------------------------------------------------
        ! 2. Rozszerzenie profilu Z na płaszczyznę XY
        !---------------------------------------------------------
        DO k = 1, nz_3d
            DO i = 1, nx
                DO j = 1, ny
                    charge_trapped3D(i, j, k) = charge_trapped_3d(k)
                END DO
            END DO
        END DO

    END SUBROUTINE GET_CHARGE_TRAPPED3D

    SUBROUTINE GET_INIT_PSI(psi, Nx, Ny, Nz, x0, y0, z0, sigma, dx, dz)
        IMPLICIT NONE
        REAL*8, INTENT(OUT) :: psi(Nx, Ny, Nz)
        INTEGER*4, INTENT(IN) :: Nx, Ny, Nz
        REAL*8, INTENT(IN) :: x0, y0, z0, sigma, dx, dz
        INTEGER*4 :: i, j, k
        REAL*8 :: x, y, z, val

        do k = 1, Nz
            do j = 1, Ny
                do i = 1, Nx
                    x=(i-1)*dx
                    y=(j-1)*dx
                    z=(k-1)*dz
                    psi(i,j,k)=initial_psi(x,y,z,x0,y0,z0,sigma)
                enddo
            enddo
        enddo

        ! calculating the norm
        val=0.0
        do k = 1, Nz
            do j = 1, Ny
                do i = 1, Nx         
                    val = val+abs(psi(i,j,k))**2*dx*dx*dz
                enddo
            enddo
        enddo

        ! normalization
        do k = 1, Nz
            do j = 1, Ny
                do i = 1, Nx         
                    psi(i,j,k) = psi(i,j,k)/sqrt(val)
                enddo
            enddo
        enddo
    END SUBROUTINE GET_INIT_PSI

    SUBROUTINE ADD_POTENTIAL(V0, potential, Nx, Ny, Nz, x0, y0, z0, sigma, dx, dz)
        IMPLICIT NONE
        REAL*8, INTENT(IN) :: V0
        REAL*8, INTENT(INOUT) :: potential(Nx, Ny, Nz)
        INTEGER*4, INTENT(IN) :: Nx, Ny, Nz
        REAL*8, INTENT(IN) :: x0, y0, z0, sigma, dx, dz
        INTEGER*4 :: i,j,k
        REAL*8 :: r2, x, y, z

        DO k=1,Nz
            z = (k-1)*dz
            DO j=1,Ny
                y = (j-1)*dx
                DO i=1,Nx
                    x = (i-1)*dx
                    r2 = (x-x0)**2 + (y-y0)**2 + (z-z0)**2
                    potential(i,j,k) = -V0 * EXP(-r2/(2.0d0*sigma**2))
                END DO
            END DO
        END DO

    END SUBROUTINE ADD_POTENTIAL


    SUBROUTINE ADD_HARMONIC_POTENTIAL(omega, m_eff, potential, Nx, Ny, Nz, x0, y0, z0, dx, dz)
    IMPLICIT NONE
    REAL*8, INTENT(IN)    :: omega, m_eff
    REAL*8, INTENT(INOUT) :: potential(Nx, Ny, Nz)
    INTEGER, INTENT(IN)   :: Nx, Ny, Nz
    REAL*8, INTENT(IN)    :: x0, y0, z0, dx, dz
    INTEGER               :: i, j, k
    REAL*8                :: r2, x, y, z, pref

    pref = 0.5d0 * m_eff * omega**2

    DO k = 1, Nz
        z = (k - 1) * dz
        DO j = 1, Ny
            y = (j - 1) * dx
            DO i = 1, Nx
                x = (i - 1) * dx
                r2 = (x - x0)**2 + (y - y0)**2 + (z - z0)**2
                potential(i,j,k) = potential(i,j,k) + pref * r2
            END DO
        END DO
    END DO

END SUBROUTINE ADD_HARMONIC_POTENTIAL

    SUBROUTINE INTERPOLATE_1D(data_coarse, nz_coarse, dz_coarse, &
                          data_fine,   nz_fine,   dz_fine)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nz_coarse, nz_fine
    REAL*8, INTENT(IN) :: dz_coarse, dz_fine
    REAL*8, INTENT(IN) :: data_coarse(nz_coarse)
    REAL*8, INTENT(OUT) :: data_fine(nz_fine)

    INTEGER :: kf, kc
    REAL*8 :: z, alpha

    do kf = 1, nz_fine

        z = (kf-1)*dz_fine

        kc = int(z/dz_coarse) + 1

        if (kc >= nz_coarse) then
            data_fine(kf) = data_coarse(nz_coarse)

        else

            alpha = (z-(kc-1)*dz_coarse)/dz_coarse

            data_fine(kf) = (1.d0-alpha)*data_coarse(kc) + &
                             alpha*data_coarse(kc+1)

        endif

    enddo

    END SUBROUTINE INTERPOLATE_1D


    SUBROUTINE GET_ELECTRIC_FIELD(potential, dx1d, dx3d,nx1d, nx3d, electric_field, electric_field_out)
        IMPLICIT NONE
        INTEGER*4, INTENT(IN) :: nx1d, nx3d
        REAL*8, INTENT(IN) :: dx1d, dx3d
        REAL*8, INTENT(IN) :: potential(nx3d)        
        REAL*8, INTENT(OUT) :: electric_field_out(nx1d)
        REAL*8 :: electric_field(nx3d)
        INTEGER*4 :: K

        electric_field(1) = -(potential(2)-potential(1))/dx3d

        DO k=2,nx3d-1

            electric_field(k)=-(potential(k+1)-potential(k-1)) &
                            /(2.d0*dx3d)

        END DO

        electric_field(nx3d)=-(potential(nx3d)- &
                                potential(nx3d-1))/dx3d

        CALL INTERPOLATE_1D(electric_field, nx3d, dx3d, electric_field_out,   nx1d,   dx1d)
        
    END SUBROUTINE GET_ELECTRIC_FIELD

    SUBROUTINE GET_ELECTRON_POTENTIAL_Z(density, nx, ny, nz3d, &
                                    dx, dz3D, z_fine, nz_fine, &
                                    x_center, y_center, potential_e)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nx, ny, nz3d, nz_fine
    REAL*8, INTENT(IN) :: density(nx,ny,nz3d)
    REAL*8, INTENT(IN) :: dx, dz3D
    REAL*8, INTENT(IN) :: z_fine(nz_fine)
    REAL*8, INTENT(IN) :: x_center, y_center

    REAL*8, INTENT(OUT) :: potential_e(nz_fine)

    INTEGER :: i, j, k, iz
    REAL*8 :: x, y, z
    REAL*8 :: rx, ry, rz, r
    REAL*8 :: dV
    REAL*8 :: eps_reg

    dV = dx*dx*dz3D

    ! skala regularizacji dla komórki źródłowej
    eps_reg = dx/2.d0

    potential_e(:) = 0.d0

    DO iz = 1, nz_fine

        DO k = 1, nz3d

            z = (k-1)*dz3D

            DO j = 1, ny

                y = (j-1)*dx

                DO i = 1, nx

                    x = (i-1)*dx

                    rx = x - x_center
                    ry = y - y_center
                    rz = z - z_fine(iz)

                    r = sqrt(rx*rx + ry*ry + rz*rz)

                    ! regularizacja osobliwości
                    r = sqrt(r*r + eps_reg*eps_reg)

                    potential_e(iz) = potential_e(iz) &
                        - density(i,j,k)*dV/r

                END DO
            END DO
        END DO

    END DO

END SUBROUTINE GET_ELECTRON_POTENTIAL_Z


SUBROUTINE GET_IPR(ipr, psi, Nx, Ny, Nz, dx, dz)
        IMPLICIT NONE
        INTEGER*4, INTENT(IN) ::Nx, Ny, Nz
        REAL*8, INTENT(IN) :: psi(Nx, Ny, Nz)
        REAL*8, INTENT(IN) :: dx, dz
        REAL*8, INTENT(OUT) ::ipr
        REAL*8 :: norm_sq

        norm_sq = sum(abs(psi)**2) * dx * dx * dz
        ipr = (sum(abs(psi)**4) * dx * dx * dz) / (norm_sq**2)

    END SUBROUTINE GET_IPR


SUBROUTINE GET_IMAGE_CHARGE(rho_img, phi_tot, phi_eps0, Nx, Ny, Nz, dx, dz)
    USE CONSTANTS, ONLY: epsilon0
    IMPLICIT NONE
    INTEGER, INTENT(IN)  :: Nx, Ny, Nz
    REAL*8,  INTENT(IN)  :: phi_tot(Nx, Ny, Nz), phi_eps0(Nx, Ny, Nz)
    REAL*8,  INTENT(IN)  :: dx, dz
    REAL*8,  INTENT(OUT) :: rho_img(Nx, Ny, Nz)

    INTEGER :: i, j, k
    REAL*8  :: dphi_c, dphi_ip, dphi_im, dphi_jp, dphi_jm, dphi_kp, dphi_km
    REAL*8  :: laplacian, inv_dx2, inv_dz2

    inv_dx2 = 1.0d0 / (dx * dx)
    inv_dz2 = 1.0d0 / (dz * dz)
    rho_img(:, :, :) = 0.0d0

    DO k = 2, Nz - 1
        DO j = 2, Ny - 1
            DO i = 2, Nx - 1
                dphi_c  = phi_tot(i,   j,   k)   - phi_eps0(i,   j,   k)
                dphi_ip = phi_tot(i+1, j,   k)   - phi_eps0(i+1, j,   k)
                dphi_im = phi_tot(i-1, j,   k)   - phi_eps0(i-1, j,   k)
                dphi_jp = phi_tot(i,   j+1, k)   - phi_eps0(i,   j+1, k)
                dphi_jm = phi_tot(i,   j-1, k)   - phi_eps0(i,   j-1, k)
                dphi_kp = phi_tot(i,   j,   k+1) - phi_eps0(i,   j,   k+1)
                dphi_km = phi_tot(i,   j,   k-1) - phi_eps0(i,   j,   k-1)

                laplacian = (dphi_ip + dphi_im + dphi_jp + dphi_jm - 4.0d0 * dphi_c) * inv_dx2 &
                          + (dphi_kp + dphi_km - 2.0d0 * dphi_c) * inv_dz2

                rho_img(i, j, k) = -epsilon0 * laplacian
            END DO
        END DO
    END DO
END SUBROUTINE GET_IMAGE_CHARGE

END MODULE UTILS