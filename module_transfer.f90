module module_transfer

    use module_constants
    use module_files
    use omp_lib

    implicit none

    integer::nphotons, n_lbins, n_scatters, initial_broadening, tot_escaped
    real(dp)::lmin_Ang,lmax_Ang,min_broadening_kms
    real(dp), allocatable:: xphotons(:,:)


    contains


    subroutine read_params_transfer(fname,nphotons,lmin_Ang,lmax_Ang,n_lbins)

        character(*),intent(in) :: fname
        integer, intent(out) :: nphotons, n_lbins
        real(dp), intent(out) :: lmin_Ang,lmax_Ang

        integer::io_stat,i,done,lpos
        character(200) :: line, name, value

        io_stat=0
        done=0
        i=1
        lpos=0


        open(10,file=fname)

        do while(io_stat==0)
            read(10,*,iostat=io_stat)line

            if (trim(line(1:1))=='[') then !changed category
                if (done==1) then
                     exit
                end if
                if (trim(adjustl(line))=='[photons]') then
                    write(*,*) '[photons]'
                    done=1
                end if
            else
                lpos = scan(line,'=')
                if (lpos==0 .or. line(1:1)=='#') cycle            
                name=trim(adjustl(line(:lpos-1)))
                value=trim(adjustl(line(lpos+1:)))         
                select case (trim(name))
                    case ('nphotons')
                        read(value,*)  nphotons
                        write(*,*) 'nphotons = ',nphotons
                    case ('lmin_Ang')
                        read(value,*)  lmin_Ang
                        write(*,*) 'lmin_Ang = ',lmin_Ang
                    case ('lmax_Ang')
                        read(value,*)  lmax_Ang
                        write(*,*) 'lmax_Ang = ',lmax_Ang
                    case ('n_lbins')
                        read(value,*)  n_lbins
                        write(*,*) 'n_lbins = ',n_lbins
                    case ('min_broadening_kms')
                        read(value,*)  min_broadening_kms
                        write(*,*) 'min_broadening_kms = ',min_broadening_kms
                    case ('initial_broadening')
                        read(value,*)  initial_broadening
                        write(*,*) 'initial_broadening = ',initial_broadening
                end select
            end if

            i=i+1
        end do

        close(10)


    


    end subroutine read_params_transfer

    subroutine find_place(arr,x,place)

        real(dp), intent(in) :: arr(:), x
        integer, intent(out) :: place

        integer::i,n

        n=size(arr)
        place=1
        do i=1,n-1
            if (x>=arr(i) .and. x<arr(i+1)) then
                place=i
                exit
            end if
        end do

    end subroutine find_place

    subroutine sample_photons(xphotons,dists,source,source_wavs,nphotons,n_lbins,flux)

        !use balance between different lines to pick a starting wavelength
        !then for each freq compute conditional cdf for position in simulated space

        integer, intent(in) :: nphotons, n_lbins
        real(dp), allocatable, intent(out) :: flux(:)
        real(dp), allocatable, intent(inout) :: xphotons(:,:)
        real(dp), allocatable, intent(in) :: source(:,:)
        real(dp), allocatable, intent(in) :: source_wavs(:), dists(:)
        
        
        real(dp), allocatable :: cdf_dists(:,:), cdf_lambs(:)
        integer::ilam,ix,nlam,nx,iphot,ind
        real(dp)::ri,dopwidth,vth_sq_times_m,upar,nu_ext,nu_cell,nu_atom
        
        allocate(xphotons(4,nphotons))
        !for every photon, track current position, current radial projection, wavelength, and number of scatterings
        allocate(flux(n_lbins))
        
        nx=size(dists)
        nlam=size(source_wavs)
        
        allocate(cdf_dists(nx+1,nlam))
        cdf_dists(1:,:) = 0.0d0
        allocate(cdf_lambs(nlam+1))
        cdf_lambs(1) = 0.0d0
        
        write(*,*) 'sample_photons: sampling ',nphotons,' photons from the source'
        do ilam=1,nlam
            cdf_lambs(ilam+1) = sum(source(:,ilam))
        end do
        cdf_lambs = cdf_lambs/cdf_lambs(size(cdf_lambs))


        do ix=1,nx
            cdf_dists(ix+1,:) = cdf_dists(ix,:) + source(ix,:)
        end do
        do ind=1,nlines
            cdf_dists(:,ind) = cdf_dists(:,ind)/cdf_dists(nx,ind)   
        end do
        
        

        do iphot=1,nphotons
            call random_number(ri)
            call find_place(cdf_lambs,ri,ind)
            xphotons(3,iphot) = source_wavs(ind)
            !I've found a starting frequency
            !now I can find where I should be
            call random_number(ri)
            call find_place(cdf_dists(:,ind),ri,ind)
            ! ind=1

            if (initial_broadening==1) then
                nu_ext = c / (xphotons(3,iphot) * 1.0d-8)
                !give photon some frequency that reflects local broadening
                !update frequency in cell frame
                vth_sq_times_m = k_B * temperature(ind) / m_H
                dopwidth = sqrt(vth_sq_times_m + (min_broadening_kms*1d5)**2)            
                upar = upar_from_gaussian(0d0,dopwidth) !draw MB distribution
                !this is directly the upar component of the velocity
                nu_ext = nu_ext * (1 - upar/c) !broadening because of emission photon frame and atom frame are shared
                xphotons(3,iphot) = c / nu_ext * 1.0d8           
            end if

            xphotons(1,iphot) = dists(ind)
            
            !all directions are random and isotropic initially -> radial projections are uniform in -1,1
            xphotons(2,iphot) = 2*(ri-0.5)
            xphotons(4,iphot) = 0 !no scatters

        end do



    end subroutine sample_photons

    function upar_from_gaussian(u_mean,sigma)
    !shamelessly adapted from LMD and RASCAS
    use module_constants
    
    implicit none
    
    real(kind=8),intent(in)       :: u_mean,sigma
    real(kind=8)                  :: r1,r2
    real(kind=8)                  :: upar_from_gaussian

    call random_number(r1)
    call random_number(r2)
    
    upar_from_gaussian = sqrt(-2.*log(r1)) * cos(2.0d0*pi*r2)
    upar_from_gaussian = upar_from_gaussian * 1.0d0 / sqrt(2.0d0) * sigma + u_mean ! width is sigma
    
    return
    
  end function upar_from_gaussian


  subroutine anisotropic_direction_Rayleigh(kin,kout,mu,bu)

    ! Shamelessly stolen from LMD and rascas
    ! ---------------------------------------------------------------------------------
    ! Sends back new direction vector kout as a function of incident direction kin, for a phase function
    ! described by P(mu) = 3/8 * (1 + mu**2) (with mu = cos(theta) = kin.kout). This is a good
    ! description, e.g., of wing scatterings on HI atoms.
    ! It is actually the phase function of Rayleigh scattering.
    ! ---------------------------------------------------------------------------------
    ! INPUTS:
    ! - kin  : normalized direction vector of incident photon
    ! - iran : state of random number generator
    ! OUTPUTS:
    ! - kout : normalized direction vector of scattered photon
    ! - mu   : dot-product between kin and kout (i.e. cos(theta))
    ! - bu   : sin(theta) (i.e. sqrt(1-mu**2))
    ! 
    ! Notes on the method : 
    ! ---------------------
    ! To draw theta values, we compute the cumulative probability from above :
    ! P(< mu) = 1/2 + 3/8 * mu + 1/8 * mu**3
    ! It is analytically integrable and invertible. The solution of this cubic polynomial
    ! is a function of the form: mu = (A+B)**(1.d0/3.d0) - (A-B)**(1.d0/3.d0)
    ! with B = 4*x-2 and A = sqrt(B**2+1)
    ! -> to get a value of mu (hence theta), we draw x in [0,1] and compute mu from the above fit
    ! ---------------------------------------------------------------------------------

    implicit none
    
    real(kind=8),intent(in)       :: kin(3)
    real(kind=8),intent(out)      :: kout(3)
    real(kind=8),intent(out)      :: mu,bu
    real(kind=8)                  :: phi,x,cti,sti,cpi,spi,ct1,st1,cp1,sp1,knorm,A,B

    call random_number(phi)
    phi = twopi * phi
    call random_number(x)
    B   = 4.d0*x - 2.d0
    A   = sqrt(B*B+1.d0)
    mu  = (A+B)**(1.d0/3.d0) - (A-B)**(1.d0/3.d0)
    ! angular description of kin in external frame (box coordinates)
    cti = kin(3)
    sti = sqrt(1.0d0 - cti**2)  ! sin(theta) is positive for theta in [0,pi]. 
    if (sti > 0) then 
       cpi = kin(1)/sti
       spi = kin(2)/sti
    else
       cpi = 1.0d0
       spi = 0.0d0
    end if
    ! angular description of kout (relative to k)
    ct1 = mu
    st1 = sqrt(1.0d0 - ct1*ct1)
    bu  = st1
    cp1 = cos(phi)
    sp1 = sin(phi)
    ! vector kout (such that indeed knew . k = ct1) in external frame (box coords.)
    kout(1) = cti*cpi*st1*cp1 + sti*cpi*ct1 - spi*st1*sp1
    kout(2) = cti*spi*st1*cp1 + sti*spi*ct1 + cpi*st1*sp1
    kout(3) = -sti*st1*cp1 + cti*ct1
    ! force normalisation at numerical precision
    knorm = sqrt(kout(1)*kout(1)+kout(2)*kout(2)+kout(3)*kout(3))
    kout  = kout / knorm

  end subroutine anisotropic_direction_Rayleigh

    subroutine transfer_photons()

        !shamelessly adapted from LMD and RASCAS
        
        ! real(dp),intent(inout)::xphotons(:,:)

        integer:: ix
        real(dp) :: prob_scatter,ir,dopwidth,vth_sq_times_m
        real(dp) :: upar,nu_cell,nu_ext,nu_atom,xc
        real(dp) :: mu,bu,uper,mfp,dx
        integer :: nphot,iphot,nx,next_step
        real(dp) :: kin(3),kout(3)
        
        xc=0.0d0

        nphot = size(xphotons,2)
        nx = size(dists)

        tot_escaped = 0
    
    !$omp parallel do default(none) &
    !$omp shared(nphot, xphotons, dists, electron_density, temperature, velocity, min_broadening_kms, nx) &
    !$omp private(iphot,ix,prob_scatter,mfp,vth_sq_times_m,dopwidth,nu_atom,nu_ext,nu_cell,upar,uper,mu,bu,ir,dx,next_step,kin,kout) &
    !$omp reduction(+:tot_escaped,n_scatters) &    
    !$omp schedule(static)        
        do iphot=1,nphot


            ! if (xphotons(1,iphot).ge.(dists(nx)) ) then
            ! if (xphotons(1,iphot).ge.dists(nx-1) .and. xphotons(2,iphot)>0) then
            if (xphotons(1,iphot).eq.dists(nx) .and. xphotons(2,iphot)>0) then
            ! if (next_step==nx) then
                tot_escaped = tot_escaped + 1
                cycle
            end if               

            ix=1
            do while(ix<nx .and. xphotons(1,iphot)>=dists(ix))
                ix=ix+1
            end do
            ix=ix-1     !ix current step

            ! write(*,*)ix,dists(ix),xphotons(1,iphot)
            
            next_step = ix + int(sign(1d0,xphotons(2,iphot)))*1
            if (next_step<=0) then
                next_step=1
            end if
            
            dx=abs(xphotons(1,iphot)-dists(next_step))
            
            ! if(ix==nx-1)write(*,*)iphot,ix,xphotons(1,iphot),xphotons(2,iphot),next_step,dx,prob_scatter
            
            
            ! if(iphot==0)write(*,*)iphot,ix,xphotons(1,iphot),xphotons(2,iphot),next_step,dx,prob_scatter
            
            prob_scatter = exp(-electron_density(next_step) * sigma_th * dx)

            mfp = 1/ (sigma_th * electron_density(next_step))
            
            
            vth_sq_times_m = k_B * temperature(next_step) / m_e
            dopwidth = sqrt(vth_sq_times_m + (min_broadening_kms*1d5)**2)

            ! if (iphot==1) then

            !     write(*,*)ix,next_step,xphotons(2,iphot),prob_scatter

            ! end if
            
            call random_number(ir)
            
            if (ir>prob_scatter) then

                n_scatters = n_scatters+1
                xphotons(4,iphot) = xphotons(4,iphot)+1
                nu_ext = c / (xphotons(3,iphot) * 1.0d-8)
                nu_cell = nu_ext * (1.0d0 - velocity(next_step)/c)
                !scatter photon
                !update frequency in cell frame

                upar = upar_from_gaussian(0d0,dopwidth) !draw MB distribution
                uper = upar_from_gaussian(0d0,dopwidth) !draw MB distribution
                !this is directly the upar component of the velocity

                ! bu=0
                ! uper=0

                ! call random_number(ir)
                ! mu = (ir-0.5)*2
                !draw a new direction 
                kin = xphotons(2,iphot)
                call anisotropic_direction_Rayleigh(kin,kout,mu,bu)


                nu_atom = nu_cell - (nu_ext * upar/c)
                nu_ext = nu_atom * (1.0d0 + velocity(next_step)/c + (upar*mu + bu*uper)/c)

                xphotons(3,iphot) = c / nu_ext * 1.0d8

                ! !new direction, need to update next step location
                ! next_step = ix+int(sign(1d0,xphotons(2,iphot)))
                ! if (iphot.eq.1) write(*,*)'scatter'
                ! if (iphot.eq.1) write(*,*)next_step
                ! !reflect when crossing 0                
                ! if (next_step<=0d0) then
                !     next_step = 1
                !     xphotons(2,iphot)=-xphotons(2,iphot)
                ! end if                
                
                !propagate photon to next cell or mfp, what ever is smaller
                !is this correct? the mean free path could be huge...
                dx=xphotons(1,iphot) +  xphotons(2,iphot) * mfp
                
                if (dx<=0d0) then
                    ! xphotons(2,iphot)=-xphotons(2,iphot)

                    xphotons(1,iphot) = - xphotons(1,iphot)
                    dx=abs(dx)
                end if

                
                xphotons(1,iphot) = min(min(dx,dists(next_step)),dists(nx)) !if scattered we travelled by mfp before
                !change directions for next step if we're not already done
                if(next_step<nx)xphotons(2,iphot)=mu
                
            else
                ! if (iphot==1) write(*,*)"no scatter:",xphotons(1,iphot),dists(ix+1)
                !no scatter, move to next dx in current direction
                !reflect when crossing 0
                ! next_step = ix+int(sign(1d0,xphotons(2,iphot)))
                if (next_step==1) then !means we have crossed the boundary
                    xphotons(2,iphot)=-xphotons(2,iphot)
                    ! next_step = 1
                end if
                xphotons(1,iphot) = dists(next_step)
                ! if(ix>nx-2)write(*,*)ix,dists(ix),xphotons(1,iphot),xphotons(2,iphot),next_step,dists(nx)

            end if

        end do
!$omp end parallel do 

    end subroutine transfer_photons

    subroutine convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)

        integer, intent(in) :: n_lbins
        real(dp), intent(in) :: lmin_Ang,lmax_Ang
        real(dp), allocatable, intent(inout) :: flux(:)

        integer::iphot,ilam,nphot,nx
        real(dp)::dlambda

        flux(:)=0d0
        nx = size(dists)


        nphot = size(xphotons,2)
        dlambda = (lmax_Ang-lmin_Ang)/n_lbins

        do iphot=1,nphot
            ilam = int((xphotons(3,iphot)-lmin_Ang)/dlambda)+1
            ! if (ilam>0 .and. ilam<=n_lbins .and. xphotons(1,iphot).ge.dists(nx-1)) then
            if (ilam>0 .and. ilam<=n_lbins .and. xphotons(1,iphot).ge.dists(nx)) then
                flux(ilam) = flux(ilam) + (h*(c/(xphotons(3,iphot))*1d-8))
            end if
        end do



        flux(:) = flux(:) * flux_tot/nphotons
        write(*,*)"Total flux:",sum(flux)," photons/s/cm^3"



    end subroutine convert_to_flux

    subroutine dump_results(fout,fout_photons,n_lbins,lmin_Ang,lmax_Ang,flux)

        integer, intent(in) :: n_lbins
        real(dp), intent(in) :: lmin_Ang,lmax_Ang
        real(dp), allocatable, intent(in) :: flux(:)
        character(*),intent(in) :: fout,fout_photons

        integer::ilam,iphot
        real(dp)::dlambda

        dlambda = (lmax_Ang-lmin_Ang)/n_lbins


        open(20,file=fout)
        write(20,*) "Wavelength (Angstrom), flux (erg/s/cm^3/Angstrom)"
        do ilam=1,n_lbins
            write(20,*) lmin_Ang+(ilam-0.5d0)*dlambda, flux(ilam)
        end do
        close(20)
        
        open(20,file=fout_photons)
        write(20,*) "Photon position (cm), photon radial projection, photon wavelength (Angstrom), number of scatters"
        do iphot=1,nphotons
            write(20,*) xphotons(:,iphot)
        end do
        close(20)

    end subroutine dump_results

end module module_transfer