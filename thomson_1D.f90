!thomson_1D.f90



program thomson_1D


use module_files
use module_transfer

implicit none

character(200) :: param_file,outname
integer :: ix,nx,noutputs,iout

call get_command_argument(1,param_file)

write(*,*) 'thomson_1D: 1D Monte Carlo simulation of Thomson scattering'

!read params and allocate arrays
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: reading input parameters'
call read_params_files(param_file,prefix,nlines,fout,fout_photons,resample_grid,boost_ne,output_dists)
call read_params_transfer(param_file,nphotons,lmin_Ang,lmax_Ang,n_lbins)

!read data_files
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: reading data files'
call read_cloudy(prefix,nlines,dists,density,temperature,electron_density,source,velocity)
nx = size(dists)

!setup transfer
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: sample photons and setup transfer'
call sample_photons(xphotons,dists,source,source_wavs,nphotons,n_lbins,flux)

!photon stats
write(*,*) "photon stats: ",nphotons," photons were setup for transfer"
write(*,*) "max wavelength: ",maxval(xphotons(2,:))," Angstroms"
write(*,*) "min wavelength: ",minval(xphotons(2,:))," Angstroms"
! write(*,*) xphotons(2,:)

noutputs = size(output_dists)

write(*,*)noutputs,output_dists

!perform mc transfer
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: performing Monte Carlo transfer'
do ix=1,nx
    ! write(*,*) 'thomson_1D: transferring photons in cell ',ix,' of ',nx
    call transfer_photons(ix,dists,density(ix),temperature(ix),electron_density(ix),velocity(ix))

    if (ix.gt.1 .and. output_dists(1) .ne. -1) then

        do iout=1,noutputs

            if (output_dists(iout)>dists(ix-1) .and. output_dists(iout)<=dists(ix)) then

                write(*,*) "step=",ix,", dist=",dists(ix)," dumping output state"

                !convert to a flux spectrum
                write(*,*) 'thomson_1D: converting to flux spectrum'
                call convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)

                write(outname,'(A,i0,A,A)')'output_',ix,'_',TRIM(fout)

                !dump results
                write(*,*) 'thomson_1D: dumping results in ',outname
                call dump_results(outname,n_lbins,lmin_Ang,lmax_Ang,flux)


            end if

        end do

    end if

end do

!photon stats
write(*,*) '*******************************************'
write(*,*) "transfer step done"
write(*,*) "photon stats: ",nphotons," photons were simulated"
write(*,*) "max wavelength: ",maxval(xphotons(2,:))," Angstroms"
write(*,*) "min wavelength: ",minval(xphotons(2,:))," Angstroms"


!convert to a flux spectrum
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: converting to flux spectrum'
call convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)



!dump results
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: dumping results in ',fout
call dump_results(fout,n_lbins,lmin_Ang,lmax_Ang,flux)

!clean up ram
! call deallocate(dists,density,temperature,electron_density,source,velocity,flux)

end program thomson_1D