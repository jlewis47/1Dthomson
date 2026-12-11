module module_files

    use module_constants

    implicit none

    real(dp), allocatable::dists(:),density(:),temperature(:),velocity(:), &
     &    source(:,:),electron_density(:),flux(:),source_wavs(:)
    character(200) :: prefix,fout,fout_photons
    real(dp) :: flux_tot,boost_ne
    real(dp),allocatable :: output_steps(:)
    integer::nlines,resample_grid,max_steps

    contains

    subroutine read_params_files(fname,prefix,nlines,fout,fout_photons,resample_grid,boost_ne,output_steps)

    character(*),intent(in) :: fname
    character(*),intent(out) :: prefix,fout,fout_photons
    real(dp),intent(out) :: boost_ne
    real(dp),allocatable,intent(out) :: output_steps(:)
    integer,intent(out) :: nlines,resample_grid

    integer::io_stat,i,done,lpos,ipos,nb_vals
    character(200) :: line, name, value, char

    io_stat=0
    done=0
    i=1
    lpos=0


    open(10,file=fname)

    do while(io_stat==0)
        read(10,'(A)',iostat=io_stat)line
        ipos = scan(line,'!')
        line = line(:ipos-1)

        if (trim(line(1:1))=='[') then !changed category
            if (done==1) then
                    exit
            end if
            if (trim(adjustl(line))=='[files]') then
                write(*,*) '[files]'
                done=1
            end if
        else
            lpos = scan(line,'=')
            if (lpos==0 .or. line(1:1)=='#') cycle            
            name=trim(adjustl(line(:lpos-1)))
            value=trim(adjustl(line(lpos+1:)))                    
            select case (trim(name))
                case ('prefix')
                    write(prefix,'(a)') trim(value)
                    write(*,*) 'prefix = ',trim(prefix)
                case ('nlines')
                    read(value,*)  nlines
                    write(*,*) 'nlines = ',nlines
                case ('boost_ne')
                    read(value,*)  boost_ne
                    write(*,*) 'boost_ne = ',boost_ne
                case ('resample_grid')
                    read(value,*)  resample_grid
                    write(*,*) 'resample_grid = ',resample_grid
                case ('fout')
                    write(fout,'(a)') trim(value)
                    write(*,*) 'fout = ',trim(fout)
                case ('fout_photons')
                    write(fout_photons,'(a)') trim(value)
                    write(*,*) 'fout_photons = ',trim(fout_photons)
                case ('max_steps')
                    read(value,*)  max_steps
                    write(*,*) 'max_steps = ',max_steps
                case ('output_steps')
                    nb_vals = 1
                    do i=1,len_trim(value)
                        if (value(i:i)==',') nb_vals = nb_vals+1
                    end do
                    allocate(output_steps(nb_vals))

                    lpos = 1
                    do i=1,nb_vals
                        ipos = scan(value(lpos:),',')
                        if (ipos>0) then
                            char = adjustl(value(lpos:lpos+ipos-2))
                            lpos = lpos+ipos
                        else
                            char = adjustl(value(lpos:))
                        end if
                        read(char,*) output_steps(i)
                    end do
                    write(*,*) 'output_steps = ',output_steps
            end select
        end if

        i=i+1
    end do

    close(10)



    end subroutine read_params_files

    subroutine read_cloudy(prefix,nlines,dists,density,temperature,electron_density,source,velocity)


    character(*),intent(in) :: prefix
    integer,intent(in) :: nlines
    real(kind=8),allocatable,intent(inout) :: dists(:),density(:),temperature(:),electron_density(:),source(:,:),velocity(:)
    character(200) :: fname,hdr
    real(kind=8) :: dummy
    real(kind=8),allocatable :: loc_dists(:),loc_density(:),loc_temperature(:),loc_electron_density(:),loc_source(:,:),loc_velocity(:)

    integer::nline,nline_big,iline,iline_big,io_stat,i,ipos,ipos2

    fname=TRIM(TRIM(prefix)//'-hydro.txt')

    write(*,*)"reading fname = ",trim(fname)

    io_stat=0
    nline=1

    OPEN(11,file=fname,iostat=io_stat)
    READ(11,'(A)',iostat=io_stat) !header

    DO WHILE(io_stat==0)
        READ(11,*,iostat=io_stat)
        nline=nline+1
        ! write(*,*)nline,io_stat
    END DO   
    CLOSE(11)
    nline = nline-1-1 !acount for header


    !these will be used for computations and can be resampled
    nline_big = resample_grid * nline
    allocate(dists(nline_big))
    allocate(density(nline_big))
    allocate(temperature(nline_big))
    allocate(electron_density(nline_big))
    allocate(velocity(nline_big))


    !these are for reading
    allocate(loc_dists(nline))
    allocate(loc_density(nline))
    allocate(loc_temperature(nline))
    allocate(loc_electron_density(nline))
    allocate(loc_velocity(nline))

    velocity(:) = 0.0d0

    write(*,*)'found ',nline,' lines in cloudy model files'

    OPEN(11,file=fname,iostat=io_stat)


    READ(11,'(A)',iostat=io_stat) !header
    iline=1
    io_stat=0

    DO WHILE(io_stat==0 .and. iline<=nline)

        READ(11,*,iostat=io_stat)loc_dists(iline),loc_density(iline),loc_electron_density(iline),dummy !ignore the other columns with super low densities
        loc_density(iline) = loc_density(iline) + dummy

        iline=iline+1

    END DO   
    CLOSE(11)   

    if (boost_ne .ne. 0d0) then
        loc_electron_density(:) = loc_electron_density(:) * boost_ne
    end if
    ! write(*,*)nline,iline,dists(nline)

    fname=TRIM(TRIM(prefix)//'-cool.txt')

    OPEN(11,file=fname,iostat=io_stat)


    READ(11,'(A)',iostat=io_stat) !header
    iline=1
    io_stat=0

    DO WHILE(io_stat==0 .and. iline<nline)

        READ(11,*,iostat=io_stat)dummy,loc_temperature(iline) !ignore the other columns with super low densities
        iline=iline+1



    END DO   
    CLOSE(11)   




    fname=TRIM(TRIM(prefix)//'-emiss.txt')

    OPEN(11,file=fname,iostat=io_stat)


    allocate(loc_source(nline,nlines))
    allocate(source(nline_big,nlines))
    allocate(source_wavs(nlines))
    write(*,*)'found ',nlines,' emission lines in cloudy emissivity files'
    write(*,*)'expecting emissivities in ergs/cm^3/s'

    READ(11,'(A)',iostat=io_stat) hdr!header

    !now get the wavlengths from the header
    do i=1,nlines
        ipos=(scan(hdr,'H'))
        hdr=hdr(ipos+1:)
        ipos2=(scan(hdr,'H'))
        ipos=scan(hdr,'1')
        read(hdr(ipos+1:ipos2-3),'(ES20.10)') source_wavs(i)
        write(*,*)'source_wavs(',i,') = ',source_wavs(i),' Angstroms'
    end do

    
    iline=1
    io_stat=0
    
    DO WHILE(io_stat==0 .and. iline<nline)
        
        READ(11,*,iostat=io_stat)dummy,loc_source(iline,:) 
        iline=iline+1
        
    END DO   
    CLOSE(11)       

    !convert from energies to numbers
    do i=1,nlines
        loc_source(:,i) = loc_source(:,i)/(h*(c/source_wavs(i)*1d-8))
    end do

    flux_tot = sum(loc_source(:,:))

    !resample grid
    do iline=1,nline

        do i=1,resample_grid


            iline_big = (iline-1) * resample_grid + i
            
            dists(iline_big) = loc_dists(iline)/resample_grid
            source(iline_big,:)=loc_source(iline,:)
            density(iline_big)=loc_density(iline)
            temperature(iline_big)=loc_temperature(iline)
            electron_density(iline_big)=loc_electron_density(iline)
            velocity(iline_big)=loc_velocity(iline)
        


        end do

    end do    


    

    end subroutine read_cloudy


end module module_files