!thomson_1D.f90



program thomson_1D


use omp_lib

use module_files
use module_transfer

implicit none


character(200) :: param_file,outname,outname_photons
integer :: nx,noutputs,iout,istep,done
integer :: nb_threads,phot_per_task,my_rank
real(dp) :: scat_per_ph,done_frac
integer::clock_rate,clock_max,t1,t2

call system_clock( t1, clock_rate, clock_max )

write(*,*) 'thomson_1D: 1D Monte Carlo simulation of Thomson scattering'

call get_command_argument(1,param_file)

nb_threads = omp_get_num_threads()
my_rank = omp_get_thread_num()

write(*,*) 'thomson_1D: Running on ',nb_threads, 'threads'

!read params and allocate arrays
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: reading input parameters'
call read_params_files(param_file,prefix,nlines,fout,fout_photons,resample_grid,boost_ne,output_steps)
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

noutputs = size(output_steps)


!perform mc transfer
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: performing Monte Carlo transfer'

phot_per_task = nphotons/nb_threads

done=0
istep=1
!!!! $omp parallel
do istep=1,max_steps



    ! write(*,*)'performing step=',istep
        ! call transfer_photons(xphotons(:,(my_rank)*phot_per_task+1:min((my_rank+1)*phot_per_task+1,nphotons)))
        call transfer_photons()

        if (output_steps(1) .ne. -1) then

            do iout=1,noutputs

                if (output_steps(iout)>istep .and. output_steps(iout)<=istep+1) then

                    write(*,*) "step=",istep,", dumping output state"

                    !convert to a flux spectrum
                    ! write(*,*) 'thomson_1D: converting to flux spectrum'
                    call convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)

                    write(outname,'(A,i0,A,A)')'output_',istep,'_',TRIM(fout)
                    write(outname_photons,'(A,i0,A,A)')'output_',istep,'_',TRIM(fout_photons)

                    !dump results
                    write(*,*) 'thomson_1D: dumping results in ',outname




                    call dump_results(outname,outname_photons,n_lbins,lmin_Ang,lmax_Ang,flux)



                end if

            end do

        end if



        done_frac=real(tot_escaped)/real(nphotons)
        scat_per_ph= real(n_scatters)/real(nphotons)
        ! if (my_rank .eq.0) then
        if(mod(istep,300).eq.0)then
            write(*,*)'step: ',istep
            write(*,'(F10.3,A)')done_frac*100d0,'% of photons have escaped so far...'
            write(*,'(F10.3,A)')  scat_per_ph," scatters per photon"
        end if
        ! end if
        if (istep==max_steps+1 .or. done_frac.ge.(0.999)) exit
end do
!!!! $omp end parallel



!photon stats
write(*,*) '*******************************************'
write(*,*) "transfer step done"
write(*,*) "photon stats: ",nphotons," photons were simulated"
write(*,'(F10.3,A)')done_frac*100d0,'% of photons escaped'
write(*,'(F10.2,A)')  scat_per_ph," scatters per photon"
write(*,*) "max wavelength: ",maxval(xphotons(3,:))," Angstroms"
write(*,*) "min wavelength: ",minval(xphotons(3,:))," Angstroms"


!convert to a flux spectrum
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: converting to flux spectrum'
call convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)



!dump results
write(*,*) '*******************************************'
write(*,*) 'thomson_1D: dumping results in ',fout
call dump_results(fout,fout_photons,n_lbins,lmin_Ang,lmax_Ang,flux)

!clean up ram
! call deallocate(dists,density,temperature,electron_density,source,velocity,flux)


call system_clock( t2, clock_rate, clock_max )
write ( *, * ) 'Elapsed real time = ', real ( t2 - t1 ) / real ( clock_rate) ,'seconds' 


end program thomson_1D