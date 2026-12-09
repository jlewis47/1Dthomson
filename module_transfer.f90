module module_transfer

    use module_constants
    use module_files

    implicit none

    integer::nphotons, n_lbins
    real(dp)::lmin_Ang,lmax_Ang,init_width_kms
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
                    case ('init_width_kms')
                        read(value,*)  init_width_kms
                        write(*,*) 'init_width_kms = ',init_width_kms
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

        integer, intent(in) :: nphotons, n_lbins
        real(dp), allocatable, intent(out) :: flux(:)
        real(dp), allocatable, intent(inout) :: xphotons(:,:)
        real(dp), allocatable, intent(in) :: source(:,:)
        real(dp), allocatable, intent(in) :: source_wavs(:), dists(:)
        
        
        real(dp), allocatable :: cdf_dists(:), cdf_lambs(:)
        integer::ilam,ix,nlam,nx,iphot,ind
        real(dp)::ri
        
        allocate(xphotons(2,nphotons))
        allocate(flux(n_lbins))
        
        nx=size(dists)
        nlam=size(source_wavs)
        
        allocate(cdf_dists(nx+1))
        cdf_dists(1) = 0.0d0
        allocate(cdf_lambs(nlam+1))
        cdf_lambs(1) = 0.0d0
        
        write(*,*) 'sample_photons: sampling ',nphotons,' photons from the source'
        do ilam=1,nlam
            cdf_lambs(ilam+1) = sum(source(:,ilam))
        end do
        cdf_lambs = cdf_lambs/cdf_lambs(size(cdf_lambs))


        do ix=1,nx
            cdf_dists(ix+1) = cdf_dists(ix) + dists(ix)
        end do
        cdf_dists(:) = cdf_dists(:)/cdf_dists(nx)   
        
        do iphot=1,nphotons
            call random_number(ri)
            call find_place(cdf_dists,ri,ind)
            xphotons(1,iphot) = dists(ind)
            call random_number(ri)
            call find_place(cdf_lambs,ri,ind)
            
            xphotons(2,iphot) = source_wavs(ind)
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
    upar_from_gaussian = upar_from_gaussian * 1.0d0 / sqrt(2.0d0) * sigma + u_mean ! width is 1 since u = x = v / vth
    
    return
    
  end function upar_from_gaussian

!     function upar_from_gaussian(xin)
!     !shamelessly stolen from LMD and RASCAS
!     use module_constants
    
!     implicit none
    
!     real(kind=8),intent(in)       :: xin
!     real(kind=8)                  :: r1,r2
!     real(kind=8)                  :: u_mean
!     real(kind=8)                  :: upar_from_gaussian

!     call random_number(r1)
!     call random_number(r2)
    
!     u_mean = 1.0d0 / xin
!     upar_from_gaussian = sqrt(-2.*log(r1)) * cos(2.0d0*pi*r2)
!     upar_from_gaussian = upar_from_gaussian * 1.0d0 / sqrt(2.0d0) + u_mean ! width is 1 since u = x = v / vth
    
!     return
    
!   end function upar_from_gaussian


  subroutine anisotropic_direction_Rayleigh(kin,kout,mu,bu)

    !shamelessly stolen from LMD and RASCAS

    ! ---------------------------------------------------------------------------------
    ! Sends back new direction vector kout as a function of incident direction kin, for a phase function
    ! described by P(mu) = 3/8 * (1 + mu**2) (with mu = cos(theta) = kin.kout). This is a good
    ! description, e.g., of wing scatterings on HI atoms.
    ! It is actually the phase function of Rayleigh scattering.
    ! ---------------------------------------------------------------------------------
    ! INPUTS:
    ! - kin  : normalized direction vector of incident photon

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
    phi = phi * pi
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

    subroutine transfer_photons(ix,dists,density,temperature,electron_density,velocity)

        !shamelessly stolen from LMD and RASCAS

        real(dp), intent(in) :: density,temperature,electron_density,velocity
        real(dp), allocatable, intent(in) :: dists(:)
        ! real(dp), allocatable, intent(inout) :: xphotons(:,:)
        integer, intent(in) :: ix

        
        real(dp) :: prob_scatter,ir,dopwidth,vth_sq_times_m
        real(dp) :: upar,nu_cell,nu_ext,nu_atom,xc,uper,r2,ruper
        integer :: nphot,iphot,nx
        real(dp)::mu,bu
        real(dp)::kin(3),knew(3)
        
        xc=0.0d0

        nphot = size(xphotons,2)
        nx = size(dists)
        kin(1) = 0
        kin(2) = 0
        kin(3) = 1

        ! write(*,*) nphot, size(xphotons,1), size(xphotons,2)

        prob_scatter = exp(-electron_density * sigma_th * dists(ix))
        ! vth_sq_times_m = 2d0 * k_B * temperature / amu
        ! dopwidth = sqrt(vth_sq_times_m / m_e + (init_width_kms*1d5)**2)
        vth_sq_times_m = 2d0 * k_B * temperature / m_e
        dopwidth = sqrt(vth_sq_times_m + (init_width_kms*1d5)**2)

        ! write(*,*)prob_scatter, electron_density, sigma_th, dists(ix), density, temperature, velocity
        ! write(*,*)vth_sq_times_m, dopwidth, k_B, temperature, m_e, init_width_kms

        do iphot=1,nphot
            nu_ext = c / (xphotons(2,iphot) * 1.0d-8)
            nu_cell = nu_ext * (1.0d0 - velocity/c)
            ! if (iphot==1) then
            !     write(*,*) 'photon ',iphot,' in cell ',ix,', with wavelength ',xphotons(2,iphot)
            ! end if
            ! write(*,*) 'photon ',iphot,' in cell ',ix,' with density ',density,' and temperature ',temperature,' and velocity ',velocity

            if (xphotons(1,iphot)==dists(ix)) then !if the photon is in this cell, we do something
                call random_number(ir)
                
                if (ir>prob_scatter) then
                    !scatter photon
                    !update frequency in cell frame


                    ! upar = upar_from_gaussian(0d0)
                    ! upar = upar_from_gaussian(1d0)
                    ! upar = upar_from_gaussian(0d0,1d0) 
                    upar = upar_from_gaussian(0d0,dopwidth) !draw MB distribution
                    !this is directly the norm of the velocity

                    ! upar = upar * dopwidth    ! upar is an x -> convert to a velocity 
                    ! write(*,*)dopwidth,upar
                    ! call random_number(ruper)
                    ! call random_number(r2)

                    ! !--CORESKIP--
                    ! uper   = sqrt(xc**2-log(ruper))*cos(twopi*r2)
                    ! !--PIKSEROC--
                    ! uper   = uper * dopwidth  ! from x to velocity 

                    !only care about the par(allel) direction

                    nu_atom = nu_cell - (nu_ext * upar/c)
                    ! nu_cell 
                    ! nu_cell = nu_cell * (1d0 + upar/c)
                    ! nu_ext = nu_cell/(1.0d0 - velocity/c) 
                    

                    ! call anisotropic_direction_Rayleigh(kin,knew,mu,bu)
                    !now we need to draw the 3d direction 
                    ! ! ! write(*,*)nu_atom,nu_ext,upar,c
                    ! ! 1D outgoing photon, mu = 1, bu = 0
                    ! ! mu=1
                    ! mu=-1

                    !draw ux/||u||
                    call random_number(mu)
                    ! mu=1
                    ! ! mu = (mu-0.5)*2
                    ! ! if (ir>0.5)  mu=1
                    bu=0
                    uper=0

                    nu_ext = nu_atom * (1.0d0 + velocity/c + (upar*mu + bu*uper)/c)

                    ! ! mu = 1
                    ! ! ! if (ir>0.5)then
                    ! ! !     mu=-1
                    ! ! ! end if                    
                    ! ! ! write(*,*)"scattered! nu_old= ",nu_ext,", nu_new=",nu_atom * (1.0d0 + velocity/c + upar/c)
                    ! ! nu_ext = nu_atom * (1.0d0 + velocity/c + (mu*upar)/c)

                    ! nu_cell = (1.0d0 - velocity/c) * nu_ext

                    ! write(*,*)"scattered! lam_new/lam_old=",(c / nu_ext * 1.0d8)/xphotons(2,iphot)
                    xphotons(2,iphot) = c / nu_ext * 1.0d8

                end if
                !propagate photon to next cell
                if (ix<nx) then
                    xphotons(1,iphot) = dists(ix+1)
                end if

            end if
        end do

    end subroutine transfer_photons

    subroutine convert_to_flux(n_lbins,lmin_Ang,lmax_Ang,flux)

        integer, intent(in) :: n_lbins
        real(dp), intent(in) :: lmin_Ang,lmax_Ang
        real(dp), allocatable, intent(inout) :: flux(:)

        integer::iphot,ilam,nphot
        real(dp)::dlambda

        flux(:)=0d0

        nphot = size(xphotons,2)
        dlambda = (lmax_Ang-lmin_Ang)/n_lbins

        do iphot=1,nphot
            ilam = int((xphotons(2,iphot)-lmin_Ang)/dlambda)+1
            if (ilam>0 .and. ilam<=n_lbins) then
                flux(ilam) = flux(ilam)+1.0d0/dlambda
            end if
        end do


        flux(:) = flux(:) * flux_tot/nphotons
        write(*,*)"Total flux:",flux_tot



    end subroutine convert_to_flux

    subroutine dump_results(fout,n_lbins,lmin_Ang,lmax_Ang,flux)

        integer, intent(in) :: n_lbins
        real(dp), intent(in) :: lmin_Ang,lmax_Ang
        real(dp), allocatable, intent(in) :: flux(:)
        character(*),intent(in) :: fout

        integer::ilam,iphot
        real(dp)::dlambda

        dlambda = (lmax_Ang-lmin_Ang)/n_lbins


        open(20,file=fout)
        write(20,*) "Wavelength (Angstrom), flux (?)"
        do ilam=1,n_lbins
            write(20,*) lmin_Ang+(ilam-0.5d0)*dlambda, flux(ilam)
        end do
        close(20)
        
        open(20,file=fout_photons)
        write(20,*) "Photon position (cm), photon wavelength (Angstrom)"
        do iphot=1,nphotons
            write(20,*) xphotons(:,iphot)
        end do
        close(20)

    end subroutine dump_results

end module module_transfer