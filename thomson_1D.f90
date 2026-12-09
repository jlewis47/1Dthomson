!thomson_1D.f90



program thomson_1D


use module_files
use module_transfer

implicit none

character(200) :: param_file
integer :: ix,nx

call get_command_argument(1,param_file)

write(*,*) 'thomson_1D: 1D Monte Carlo simulation of Thomson scattering'

!read params and allocate arrays
write(*,*) 'thomson_1D: reading input parameters'
call read_params_files(param_file,prefix,nlines,fout,fout_photons,resample_grid,boost_ne)
call read_params_transfer(param_file,nphotons,lmin_Ang,lmax_Ang,n_lbins)

!read data_files
write(*,*) 'thomson_1D: reading data files'
call read_cloudy(prefix,nlines,dists,density,temperature,electron_density,source,velocity)
nx = size(dists)

!setup transfer
write(*,*) 'thomson_1D: sample photons and setup transfer'
call sample_photons(xphotons,dists,source,source_wavs,nphotons,n_lbins,flux)

!photon stats
write(*,*) "photon stats: ",nphotons," photons were setup for transfer"
write(*,*) "max wavelength: ",maxval(xphotons(2,:))," Angstroms"
write(*,*) "min wavelength: ",minval(xphotons(2,:))," Angstroms"
! write(*,*) xphotons(2,:)


!perform mc transfer
write(*,*) 'thomson_1D: performing Monte Carlo transfer'
do ix=1,nx
    ! write(*,*) 'thomson_1D: transferring photons in cell ',ix,' of ',nx
    call transfer_photons(ix,dists,density(ix),temperature(ix),electron_density(ix),velocity(ix))
end do

!photon stats
write(*,*) "photon stats: ",nphotons," photons were simulated"
write(*,*) "max wavelength: ",maxval(xphotons(2,:))," Angstroms"
write(*,*) "min wavelength: ",minval(xphotons(2,:))," Angstroms"


!convert to a flux spectrum
write(*,*) 'thomson_1D: converting to flux spectrum'
call convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)



!dump results
write(*,*) 'thomson_1D: dumping results in ',fout
call dump_results(fout,n_lbins,lmin_Ang,lmax_Ang,flux)

!clean up ram
! call deallocate(dists,density,temperature,electron_density,source,velocity,flux)

end program thomson_1D