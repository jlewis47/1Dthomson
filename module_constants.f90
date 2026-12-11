!module_constants
module module_constants

    implicit none

    integer, parameter :: dp = kind(1.0d0)

    real(dp), parameter :: sigma_th = 6.6524587158d-25 ! Thomson cross-section [cm^2]
    real(dp), parameter :: c = 2.99792458d10 ! speed of light [cm/s]
    real(dp), parameter :: k_B = 1.380649d-16 ! Boltzmann constant [erg/K]
    real(dp), parameter :: h=6.62607015e-27
    ! real(dp), parameter :: m_e = 5.4858e-4 ! electron mass [atomic mass units]
    real(dp), parameter :: m_e = 9.1093837015d-28  ! electron mass [g]
    real(dp), parameter :: m_H = 1.67262192595d-24 ! proton mass [g]
    real(dp), parameter :: amu = 1.66053906660d-24 ! atomic mass unit [g]
    real(dp), parameter :: pi  = 3.1415926535898d0  
    real(dp), parameter :: twopi = 2.0d0 * pi

end module module_constants