c 1_seaice3d.f

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c This program uses the finite volume method of Patankar (1980)
c   and Ferziger and Peric (2002) to solve the unsteady heat
c   conduction equation on a cartesian grid.  It builds on the
c   solution code provided by Ferziger and Peric (2002) to solve
c   the problem of heat transfer through snow and sea ice to
c   control the growth of the ice below.  Specifically, I am
c   solving the 3D version of Eqn. 4.42 in Patankar (1980), using
c   the discretization given in Section 4.4-2 of that book.
c
c   INPUTS:
c   To simulate an evolving and spatially variable snow cover and the
c   corresponding sea ice growth.
c   1) Snow depth distribution, snow_d(nx,ny) (m), from SnowDunes /
c      SnowModel.
c   2) SnowModel forcing, one value of each per time step.
c        sden  = snow density (kg/m^3)
c        tsfc  = snow surface (skin) temperature (C)
c   3) Thermal conductivity, one value per time step.
c        scond = snow thermal conductivity (W/(m K))
c
c   OUTPUTS: 
c   temperature.gdat          temperature (C)
c   heat_matrix.gdat          air=-1, snow=1, ice=2, ocean=-2
c   ice_thickness.gdat        ice thickness (m)
c   heat_fluxes.gdat          Qx, Qy, Qz, and magnitude (W/m^2)
c   heat_fluxes_top_bot.gdat  vertical fluxes at the snow-air and
c                             ice-water interfaces (W/m^2)
c
c   CONTACT: For running the code, and all other questions, 
c   please contact Annabel Schön(annabel.schoen@gmail.com).
c   This is an outline of the model.  The code inside the
c   subroutines has been removed (comments are included).
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      implicit none

c ADD YOUR DATA DIRECTORIES AND INPUT FILE NAMES HERE.
      character*(*) in_dir,out_dir,snow_file,forcing_file
      parameter (in_dir='PATH/TO/INPUT/DATA/')
      parameter (out_dir='PATH/TO/OUTPUT/DATA/')
      parameter (snow_file='SNOW_DEPTH_FILE.gdat')
      parameter (forcing_file='FORCING_FILE.gdat')

c Define the number of full control volumes in the x, y, and z
c   directions (not including the boundary control volumes).
      integer ii,jj,kk
      parameter (ii=100,jj=100,kk=100)

c Add the boundary control volumes to the dimension environment.
      integer nx,ny,nz
      parameter (nx=ii+2,ny=jj+2,nz=kk+2)

      integer nxyz
      parameter (nxyz=nx*ny*nz)

      integer i,nxm,j,nym,k,nzm
      integer iter,max_iter,nxy,li(nx),lk(nz)

      real dt

c Control-volume dimensions.
      real xmin,xmax,x(nx),xc(nx),dx(nx),delx(nx)
      real ymin,ymax,y(ny),yc(ny),dy(ny),dely(ny)
      real zmin,zmax,z(nz),zc(nz),dz(nz),delz(nz)

      real Sc,Sp
c Evolving snow thermal conductivity value from simple snow model. This
c   is a constant value updated for the entire domain at each time step.
      real cond_const_snow

c The ice thermal conductivity stays the same.
      real cond_const_ice

c Evolving snow density value from simple snow model. This
c   is a constant value updated for the entire domain at each time step.
      real density_const_snow

c The ice density stays the same.
      real density_const_ice

      real spec_heat_const_snow,spec_heat_const_ice

      real salt_flag,beta_sal,sal_const,xLf,xmu_sal,solve_3D_flag

      real bndry_cond_top(nx,ny)
      real bndry_cond_bot
      real temp_init

      real temp(nx,ny,nz),tempo(nx,ny,nz)

      real topo_ice(nx,ny)
      real thickness_ice(nx,ny)
      real snow_d(nx,ny)
      real heat_matrix(nx,ny,nz)

      real cond(nx,ny,nz)
      real density(nx,ny,nz)
      real spec_heat(nx,ny,nz)

c Heat fluxes within the snow and ice.
      real Qx(nx,ny,nz)
      real Qy(nx,ny,nz)
      real Qz(nx,ny,nz)
      real Qxyz_mag(nx,ny,nz)

c Vertical heat fluxes at the snow-air (Qt_2d) and ice-water (Qb_2d)
c   interfaces.
      real Qt_2d(nx,ny)
      real Qb_2d(nx,ny)

c The vertical grid cell coordinate of the lowest ice grid cell (the
c   one at the ice-water interface).
      integer k_ice_bot(nx,ny)

      real Fw,grid_dz
      real undef

c Skin temperature of snow, calculated by SnowModel.
      real tsfc

c Snow variables from the simple snow model.
      real swed,snod,sden,scond

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c Define the grid dimensions in the x, y, and z directions.
      xmin = 0.0
      xmax = 100.0
      ymin = 0.0
      ymax = 100.0
      zmin = 0.0
      zmax = 5.0

c Define whether you want to include salinity in the ice property
c   calculations (salt_flag=1.0), or if you want to use freshwater
c   ice (salt_flag=0.0).
      salt_flag = 1.0

c If solve_3D_flag = 1.0, then account for 3D heat transfers.  If
c   solve_3D_flag = 0.0, then force the solution to just solve the
c   system of equations assuming heat transfers are 1D (vertical)
c   only.
      solve_3D_flag = 1.0

c Density of the material (kg/m^3).

c   Snow.
      density_const_snow = 300.0
c   Freshwater and sea ice.
      density_const_ice = 917.0

c Specific heat of the material (J/(kg K)).
c   Snow.
      spec_heat_const_snow = 2054.0

c   Freshwater and sea ice.
      spec_heat_const_ice = 2093.0

c Thermal conductivity of the material (J/(m s K)).
c   Snow.

c   Freshwater ice.
      cond_const_ice = 2.03

c Sea ice salinity, if constant (o/oo).
      sal_const = 3.2

c Sea ice salinity-thermal conductivity coefficient (W/(m o/oo)).
      beta_sal = 0.117

c Sea ice salinity-specific heat coefficient (K).
      xmu_sal = 0.054

c Latent heat of fusion for freshwater/ice.
      xLf = 3.34e5

c Initial snow and ice condition temperature (C).
      temp_init = -1.8

c Initial upper boundary temperatures (C).
      do i=1,nx
        do j=1,ny
          bndry_cond_top(i,j) = -35.0
        enddo
      enddo

c Fixed lower boundary temperature (C).
      bndry_cond_bot = -1.95

c Ocean heat flux to the ice.
      Fw = 0.0

c Source terms in the heat transfer equation.  See Section 4.2-5
c   of Patankar.
      Sc = 0.0
      Sp = 0.0

c Time step (seconds; 3600 secs = 1 hour; 10800 secs = 3 hours).
c   This code should run with any time step you provide, even daily
c   (there is not a numerical stabilty requirement; the solution
c   scheme is a 3-level, fully implicit scheme).
      dt = 10800.0

c Maximum number of time steps.
c This last iter corresponds to 00Z25MAY2020. This is the start of the
c   melt period observed during MOSAiC.
      max_iter = 2384

c Provide an undefined value.
      undef = -9999.0

c OPEN THE OUTPUT FILES.

c Open the data output file.  Here I am just saving the interior
c   grid cells, not the boundary cells.
      open (41,file=out_dir//'temperature.gdat',
     &  form='unformatted',access='direct',recl=4*ii*jj*kk,
     &  status='replace')

c Open an output file for the snow and ice distribution matrix.
      open (42,file=out_dir//'heat_matrix.gdat',
     &  form='unformatted',access='direct',recl=4*ii*jj*kk,
     &  status='replace')

c Open an output file for the snow and ice distribution matrix.
      open (43,
     &  file=out_dir//'ice_thickness.gdat',
     &  form='unformatted',access='direct',recl=4*ii*jj,
     &  status='replace')

c Open an output file for the 3D heat fluxes (the second "4" here
c   is for the 4 variables: the fluxes in each direction, and the
c   overall magnitude of the fluxes.
      open (44,file=out_dir//'heat_fluxes.gdat',
     &  form='unformatted',access='direct',recl=4*4*ii*jj*kk,
     &  status='replace')

c Open an output file for the heat fluxes at the snow-air interface
c   and the ice-water interface.
      open (45,file=out_dir//'heat_fluxes_top_bot.gdat',
     &  form='unformatted',access='direct',recl=4*2*ii*jj,
     &  status='replace')

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c Create arrays that define the control volume boundaries, cell
c   centers, etc.
      CALL BUILD_GRID (nx,ii,nxm,ny,jj,nym,nz,kk,nzm,xmin,xmax,
     &  x,xc,dx,delx,ymin,ymax,y,yc,dy,dely,zmin,zmax,z,zc,dz,delz)

c Create the working arrays for converting 3D indices to 1D.
      CALL INDICES_3D_TO_1D (nxy,li,lk,nx,ny,nz)

c Initialize the heat equation variables.
      CALL INIT_HEAT_EQN (nx,ny,nz,nxm,nym,temp,temp_init,
     &  bndry_cond_bot,tempo,bndry_cond_top)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c RUN THE MODEL.

c The program that generated this input file called nx=ii here,
c   etc.
      open (822, file=in_dir//snow_file,
     &      form='unformatted',access='direct',recl=4*nx*ny) 

c Read the snow, tsfc and snow thermal conductivity data file. This file 
c   has 2928 time steps, starting 03Z01aug2019, and is 3-hourly.
      open (823,file=in_dir//forcing_file,
     &  form='unformatted',access='direct',recl=4*5)

c Loop through in time.
      do 100 iter=1,max_iter

        print *,'          time step: ',iter

c Read in the met forcing for this time step.
        read (823,rec=iter) swed, snod, sden, tsfc, scond

        do i=1,nx
          do j=1,ny
            bndry_cond_top(i,j) = tsfc
            cond_const_snow = scond
            density_const_snow = sden
          enddo
        enddo

c Provide the sea ice and snow thickness information.  topo_ice
c   is the thickness of the ice above the water level,
c   thickness_ice is the total thickness of the ice.  Therefore,
c   the amount of ice above the water level is topo_ice, and the
c   amount below the water level is (thickness_ice - topo_ice).
c   The snow depth is snow_d.

c Initialize the level sea ice at time step 644 = 20 OCT Z12 2019.
c   This is when MOSAiC observed start of Runway freeze-up. The 
c   formation of the FYI at the Runway was observed from panoramic 
c   photography (Itkin et al., 2023).
 
c ADJUST THIS TIME STEP AS NEEDED.
        if (iter.lt.644) then

c Initialize level sea ice and snow depth from snow dunes.
          do i=1,nx
            do j=1,ny
              snow_d(i,j)    = 0.0
              topo_ice(i,j)      = 0.0  
              thickness_ice(i,j) = 0.0  
            enddo
          enddo

        goto 999

        elseif (iter.eq.644) then

c Initialize level sea ice and snow depth from snow dunes. Initialize
c   the ice thickness to 0.05 m, as in Itkin and Liston (2025).
          do i=1,nx
            do j=1,ny
              topo_ice(i,j)      = 0.0  
              thickness_ice(i,j) = 0.05
            enddo
          enddo

          read (822,rec=iter) ((snow_d(i,j),i=1,nx),j=1,ny)
        
        else

          read (822,rec=iter) ((snow_d(i,j),i=1,nx),j=1,ny)

        endif

c ******************************************************
c ******************************************************
c ******************************************************

c Build the heat equation snow and ice matrix.
        CALL SNOW_ICE_MATRIX (nx,ny,nz,topo_ice,snow_d,zmax,
     &    zmin,thickness_ice,heat_matrix,grid_dz,k_ice_bot)

c Build the snow and ice physical property matrices. 
        CALL PROPERTIES_MATRICES (nx,ny,nz,cond_const_ice,
     &    density_const_ice,spec_heat_const_ice,cond_const_snow,
     &    density_const_snow,spec_heat_const_snow,heat_matrix,
     &    cond,density,spec_heat,salt_flag,beta_sal,sal_const,
     &    bndry_cond_bot,xLf,xmu_sal,temp)

c Solve for the temperature distribution in the snow and ice matrix.

c If solve_3D_flag = 1.0, then account for 3D heat transfers.  If
c   solve_3D_flag = 0.0, then just solve the system of equations
c   assuming heat transfers are 1D (vertical) only.
        if (solve_3D_flag.eq.1.0) then

          CALL SOLVE_3D_HEAT_EQN (nx,ny,nz,nxm,nym,nzm,iter,nxyz,
     &      Sc,Sp,dt,temp,dx,dy,dz,bndry_cond_bot,bndry_cond_top,
     &      cond,density,spec_heat,nxy,tempo,li,lk,heat_matrix)

        elseif (solve_3D_flag.eq.0.0) then

          CALL SOLVE_1D_HEAT_EQN (nx,ny,nz,nxm,nym,nzm,iter,Sc,
     &      Sp,dt,temp,dz,bndry_cond_bot,bndry_cond_top,cond,density,
     &      spec_heat,tempo,heat_matrix)

        endif

c Calculate the heat fluxes in all three directions.
        CALL HEAT_FLUX (nx,ny,nz,nxm,nym,nzm,heat_matrix,temp,
     &    cond,Qx,Qy,Qz,Qxyz_mag,dx,dy,dz,undef,Qb_2d,Qt_2d)

c Solve for the resulting growth/decay of ice at the ice-ocean
c   interface.  This is solving for dh/dt, to provide and update
c   to the thickness_ice(i,j) distribution.  Let the ice topo
c   and snow thickness stay the same, and also keep the same ice
c   reference level.  Just update the growth at the bottom ice
c   surface, which means update the "thickness_ice" variable.
        CALL GROW_ICE (nx,ny,Fw,xLf,dt,bndry_cond_bot,Qb_2d,
     &    density_const_ice,thickness_ice,salt_flag,xmu_sal,
     &    sal_const)

c SAVE THE DATA ARRAYS.  JUST SAVE THE INTERIOR GRID CELLS, NOT
c   THE BOUNDARY GRID CELLS.

  999   continue 
  
c Save the temperature distribution.
        write (41,rec=iter) (((temp(i,j,k),i=2,nxm),j=2,nym),k=2,nzm)

c Save the air, snow, ice, and ocean matrix.
        write (42,rec=iter)
     &    (((heat_matrix(i,j,k),i=2,nxm),j=2,nym),k=2,nzm)

c Save the ice thickness.
        write (43,rec=iter) ((thickness_ice(i,j),i=2,nxm),j=2,nym)

c Save the heat fluxes in all three directions, and the overall
c   magnitude of the fluxes.
        write (44,rec=iter)
     &    (((Qx(i,j,k),i=2,nxm),j=2,nym),k=2,nzm),
     &    (((Qy(i,j,k),i=2,nxm),j=2,nym),k=2,nzm),
     &    (((Qz(i,j,k),i=2,nxm),j=2,nym),k=2,nzm),
     &    (((Qxyz_mag(i,j,k),i=2,nxm),j=2,nym),k=2,nzm)

c Save the vertical heat fluxes at the top and bottom surfaces of
c   the snow and ice matrix.
        write (45,rec=iter)
     &    ((Qt_2d(i,j),i=2,nxm),j=2,nym),
     &    ((Qb_2d(i,j),i=2,nxm),j=2,nym)

  100 continue

      stop
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE HEAT_FLUX (nx,ny,nz,nxm,nym,nzm,heat_matrix,temp,
     &  cond,Qx,Qy,Qz,Qxyz_mag,dx,dy,dz,undef,Qb_2d,Qt_2d)

      implicit none

c Past in and out.
      integer nx,ny,nz,nxm,nym,nzm

      real heat_matrix(nx,ny,nz)
      real temp(nx,ny,nz)
      real cond(nx,ny,nz)

      real Qb_2d(nx,ny)
      real Qt_2d(nx,ny)

      real Qx(nx,ny,nz)
      real Qy(nx,ny,nz)
      real Qz(nx,ny,nz)
      real Qxyz_mag(nx,ny,nz)

      real dx(nx),dy(ny),dz(nz)
      real undef

c Internal.
      integer i,j,k

      real Qw(nx,ny,nz)
      real Qe(nx,ny,nz)
      real Qs(nx,ny,nz)
      real Qn(nx,ny,nz)
      real Qb(nx,ny,nz)
      real Qt(nx,ny,nz)

c Calculate the heat flux components in all three directions, and the
c   magnitude of the fluxes.  Use centered differences for the dT/dx,
c   etc., terms.  The boundary grid cells are not used, so do not
c   calculate those.

c Be sure and account for the harmonic mean used to calculate the
c   thermal conductivity in the temperature solution.  These are
c   the fluxes at the control volume walls.

c Extract the 2D flux distribution at the control volume walls of
c   the snow-air and ice-water interfaces.  These correspond to the
c   fluxes that affect the atmosphere above and that grow or melt
c   ice below, respectively.

c Assume the flux at the center of the control volume is the average
c   of the fluxes at the control volume walls.

c Calculate the magnitude of the fluxes.

c Set all control volumes that are not either snow (heat_matrix=1.0)
c   or ice (heat_matrix=2.0) to undef.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE GROW_ICE (nx,ny,Fw,xLf,dt,bndry_cond_bot,Qb_2d,
     &  density_const_ice,thickness_ice,salt_flag,xmu_sal,
     &  sal_const)

      implicit none

c Past in and out.
      integer nx,ny

      real thickness_ice(nx,ny)
      real Qb_2d(nx,ny)

      real Fw,xLf,dt,density_const_ice,bndry_cond_bot,salt_flag,
     &  xmu_sal,sal_const

c Internal.
      integer i,j
      real coef1,coef2

c Here I have assumed that the (ro*co(Tm-T)) term in Eqn. 5 of B&L
c   is zero because at the ice-ocean interface, T=Tm.  Note that
c   this term will need to be included at the top of the ice-
c   cover when accounting for melting from above.  Here coef2 =
c   dt/q(S,T) in B&L Eqn. 5.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE PROPERTIES_MATRICES (nx,ny,nz,cond_const_ice,
     &  density_const_ice,spec_heat_const_ice,cond_const_snow,
     &  density_const_snow,spec_heat_const_snow,heat_matrix,
     &  cond,density,spec_heat,salt_flag,beta_sal,sal_const,
     &  bndry_cond_bot,xLf,xmu_sal,temp)

      implicit none

c Past in and out.
      integer nx,ny,nz

      real cond_const_snow,density_const_snow,spec_heat_const_snow
      real cond_const_ice,density_const_ice,spec_heat_const_ice
      real salt_flag,beta_sal,sal_const,bndry_cond_bot,xLf,xmu_sal

      real heat_matrix(nx,ny,nz)

      real cond(nx,ny,nz)
      real density(nx,ny,nz)
      real spec_heat(nx,ny,nz)
      real temp(nx,ny,nz)

c Internal.
      integer i,j,k
      real cond_const_big

c This is a thermal conductivity that is much larger than any of the
c   snow or ice conductivities that will be encountered.  It is used
c   to make parts of the domain highly conductive, and do make
c   boundary condition temperatures prevail right up to the control
c   volume interface.

c Update the properties of the snow and ice matrix.
c   For the snow, the spatial variability in these properties
c   needs to be included here.
c Snow.
c Ice.
c Freshwater ice.
c Saltwater ice.
c Because of how I force the temperature boundary conditions at
c   internal control volumes, what I use for density and specific
c   heat for the air and water grid cells does not matter.  So here
c   I use ice properties.  For the case of thermal conductivity,
c   the values are set to be large enough that they offer negligible
c   resistance compared to the snow and ice materials.  This means
c   that when I force the control volumes to have the boundary
c   condition temperatures, that temperature prevails right up to
c   the boundary of the control volume.  Note that this should
c   influence how you calculate boundary fluxes to grow ice and
c   melt snow.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE SOLVE_3D_HEAT_EQN (nx,ny,nz,nxm,nym,nzm,iter,nxyz,
     &  Sc,Sp,dt,temp,dx,dy,dz,bndry_cond_bot,bndry_cond_top,
     &  cond,density,spec_heat,nxy,tempo,li,lk,heat_matrix)

      implicit none

c Past in and out.
      integer nx,ny,nz,nxm,nym,nzm,iter,nxyz,nxy

      integer li(nx),lk(nz)

      real Sc,Sp,dt

      real temp(nx,ny,nz)
      real tempo(nx,ny,nz)
      real dx(nx),dy(ny),dz(nz)

      real bndry_cond_bot
      real bndry_cond_top(nx,ny)

      real heat_matrix(nx,ny,nz)

      real cond(nx,ny,nz)
      real density(nx,ny,nz)
      real spec_heat(nx,ny,nz)

c Internal.
      integer i,j,k,ijk

      real tempoo(nx,ny,nz)

      real aw(nx,ny,nz)
      real ae(nx,ny,nz)
      real as(nx,ny,nz)
      real an(nx,ny,nz)
      real ab(nx,ny,nz)
      real at(nx,ny,nz)

      real b_Sc(nx,ny,nz)
      real b_Sp(nx,ny,nz)
      real b(nx,ny,nz)
      real ap(nx,ny,nz)

      real beta_3lev,a0p

c It may be inefficient to have both "distributed" and "column"
c   versions of the coefficient and solution arrays, but the
c   distributed version is more intuitive, and the equation
c   solver is in column format.
      real v_ae(nxyz)
      real v_aw(nxyz)
      real v_as(nxyz)
      real v_an(nxyz)
      real v_ab(nxyz)
      real v_at(nxyz)
      real v_ap(nxyz)
      real v_b(nxyz)
      real v_temp(nxyz)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c In the IMPLICIT 3-LEVEL time solution scheme, beta_3lev = 0.0 for
c   the first time step, and beta_3lev = 1.0 for all following time
c   steps.

c Shift the solutions in time; this is used by the IMPLICIT
c   3-LEVEL scheme.  TEMP has the fixed boundary conditions at
c   the first iterations, and TEMPO will receive them here.
c   TEMPOO will not have any fixed boundary conditions at the
c   first iteration, but it does not matter because beta_3lev
c   = 0.0 during the first time step.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c Discretize the diffusion terms (Eqn. 4.35 in F&P) and (Eqns.
c   4.46a througn 4.46f in Patankar).

c These are Eqns. 4.9 in Patankar for ke and kw.  See the notes below
c   for what I am using instead (they give the same result).

c Instead I am using Eqn. 4.11 in Patankar, where delxe+ = dxE/2 and
c   delxe- = dxP/2.  Then these are merged with 4.46a - 4.46f to get
c   the aE, aW, etc., coefficients.  Note that I don't need the fe
c   calculations anymore.

c Define the source term contributions (the Sc and Sp parts of
c   Eqns. 4.46h and 4.46i in Patankar).

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c Force internal temperatures to match the required boundary
c   conditions at the appropriate grid cells.  This will make
c   all of the air and water grid cells have the boundary
c   condition temperatures.  And the high thermal conductivity
c   values that have been assigned to these grid cells force the
c   temperatures to fill the entire grid cell with the boundary
c   condition temperature.  This also means that if you use the
c   harmonic mean approach to calculating the fluxes at the
c   boundaries of the control volumes, then you will get the
c   actual flux at the boundary and you will not have to look
c   deep into the snow or ice to get the temperature gradients
c   and the associated boundary fluxes.
c Above the snow.
c Below the ice.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c DEFINE THE BOUNDARY CONDITIONS.

c Prescribe the temperatures along the top boundary (all grid
c   cells, including the boundary cells).  Note that the corner
c   grid cells do not have to be defined.

c Prescribe the temperatures along the bottom boundary.

c Zero gradient along the east boundary.
 
c Zero gradient along the west boundary.
 
c Zero gradient along the south boundary.

c Zero gradient along the north boundary.

c Zero gradient along the bottom boundary.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c The time discretization is the IMPLICIT 3-LEVEL scheme.  During
c   the first time step TEMPOO has not been initialized with any
c   fixed boundary conditions, but this is okay because beta_3lev =
c   0.0 for the first time step.  a0p is the coefficient in Eqn.
c   4.46g of Patankar.  The
c     ((1.0+beta_3lev)*tempo-0.5*beta_3lev*tempoo)
c   term is the right side of Eqn. 6.52 in F&P.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c SOLVE THE SYSTEM OF EQUATIONS.

c Solve the system of equations while accounting for full 3D heat
c   fluxes.

c Prepare to run the (ijk) solver.  Convert from the (i,j,k) notation
c   to the (ijk) notation that the 3D solver uses.

c Build the required vector arrays.  Only the interior points are
c   required.  Also note that the original F&P SIP solver code
c   assumed the coefficents had negative signs in front of them (as
c   done in Eqn. 4.35 of F&P).  The above creation of the coefficients
c   follows the formulation of the coefficients defined in Patankar,
c   Eqns. 4.46a - 4.46f.  Now I put the negative signs in here
c   to match the requirements of the SIP solver.  I tried to get rid
c   of the negative signs, and the SIP solver converged much slower
c   (and of course I don't understand why).  So for now we will keep
c   the negative-sign implementation.

c The solution array must include the boundary values.

c Run the (ijk) solver.

c Convert the solution array back to (i,j,k) notation.  Note
c   that the top and bottom boundares still have the prescribed
c   temperatures that were put there before the equations were
c   solved.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c UPDATE THE ZERO-GRADIENT BOUNDARY CONDITIONS.
 
c Zero gradient along the east boundary.

c Zero gradient along the west boundary.
 
c Zero gradient along the south boundary.

c Zero gradient along the north boundary.

c Zero gradient along the bottom boundary.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE SOLVE_1D_HEAT_EQN (nx,ny,nz,nxm,nym,nzm,iter,Sc,
     &  Sp,dt,temp,dz,bndry_cond_bot,bndry_cond_top,cond,density,
     &  spec_heat,tempo,heat_matrix)

      implicit none

c Past in and out.
      integer nx,ny,nz,nxm,nym,nzm,iter

      real Sc,Sp,dt

      real temp(nx,ny,nz)
      real tempo(nx,ny,nz)
      real dz(nz)

      real bndry_cond_bot
      real bndry_cond_top(nx,ny)

      real heat_matrix(nx,ny,nz)

      real cond(nx,ny,nz)
      real density(nx,ny,nz)
      real spec_heat(nx,ny,nz)

c Internal.
      integer i,j,k

      real tempoo(nx,ny,nz)

      real ab(nx,ny,nz)
      real at(nx,ny,nz)

      real b_Sc(nx,ny,nz)
      real b_Sp(nx,ny,nz)
      real b(nx,ny,nz)
      real ap(nx,ny,nz)

      real beta_3lev,a0p

c These are the arrays passed to the 1-D equation solver.
      real ab_1d(nz)
      real at_1d(nz)
      real ap_1d(nz)
      real b_1d(nz)
      real temp_1d(nz)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c In the IMPLICIT 3-LEVEL time solution scheme, beta_3lev = 0.0 for
c   the first time step, and beta_3lev = 1.0 for all following time
c   steps.

c Shift the solutions in time; this is used by the IMPLICIT
c   3-LEVEL scheme.  TEMP has the fixed boundary conditions at
c   the first iterations, and TEMPO will receive them here.
c   TEMPOO will not have any fixed boundary conditions at the
c   first iteration, but it does not matter because beta_3lev
c   = 0.0 during the first time step.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c Discretize the diffusion terms (Eqn. 4.35 in F&P) and (Eqns.
c   4.46a througn 4.46f in Patankar).

c These are Eqns. 4.9 in Patankar for ke and kw.  See the notes below
c   for what I am using instead (they give the same result).

c Instead I am using Eqn. 4.11 in Patankar, where delxe+ = dxE/2 and
c   delxe- = dxP/2.  Then these are merged with 4.46a - 4.46f to get
c   the aE, aW, etc., coefficients.  Note that I don't need the fe
c   calculations anymore.

c Define the source term contributions (the Sc and Sp parts of
c   Eqns. 4.41d and 4.41e in Patankar).

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c Force internal temperatures to match the required boundary
c   conditions at the appropriate grid cells.  This will make
c   all of the air and water grid cells have the boundary
c   condition temperatures.
c Above the snow.
c Below the ice.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c DEFINE THE BOUNDARY CONDITIONS.

c Prescribe the temperatures along the top boundary (all grid
c   cells, including the boundary cells).  Note that the corner
c   grid cells do not have to be defined.

c Prescribe the temperatures along the bottom boundary.

c Zero gradient along the bottom boundary.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c The time discretization is the IMPLICIT 3-LEVEL scheme.  During
c   the first time step TEMPOO has not been initialized with any
c   fixed boundary conditions, but this is okay because beta_3lev =
c   0.0 for the first time step.  a0p is the coefficient in Eqn.
c   4.41c of Patankar, and ap is from Eqn. 4.41e.  The
c     ((1.0+beta_3lev)*tempo-0.5*beta_3lev*tempoo)
c   term is the right side of Eqn. 6.52 in F&P.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c SOLVE THE SYSTEM OF EQUATIONS.

c Solve the system of equations while accounting for only 1D heat
c   transfers.

c To do this, loop through x and y, extracting the vertical z arrays
c   required to solve the system of equations along each (x,y)
c   profile.  Then rebuild the temperature distribution from each
c   of these profiles.

c Boundary values are only required for the temperature array.

c Check these - signs.

c Run the 1D, Tri-Diagonal Matrix Algorithm (TDMA) solver.

c Rebuild the 3D temperature array using the individual 1D profiles.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

c UPDATE THE ZERO-GRADIENT BOUNDARY CONDITIONS.
 
c Zero gradient along the east boundary.

c Zero gradient along the west boundary.
 
c Zero gradient along the south boundary.

c Zero gradient along the north boundary.

c Zero gradient along the bottom boundary.

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE SNOW_ICE_MATRIX (nx,ny,nz,topo_ice,snow_d,zmax,
     &  zmin,thickness_ice,heat_matrix,grid_dz,k_ice_bot)

c Regrid the snow and ice thickness distributions to the 3D heat
c   equation grid.  Here, and for the snow depth, round the
c   thicknesses up or down to fit the high-resolution (like cm)
c   heat transfer grid.  So here we are keeping track of the
c   actual thicknesses and depths, while using some reasonable
c   approximation for the heat transfer solution.  air = -1.0,
c   snow = 1.0, ice = 2.0, ocean = -2.0.

      implicit none

c Past in and out.
      integer nx,ny,nz

      real topo_ice(nx,ny)
      real snow_d(nx,ny)
      real thickness_ice(nx,ny)
      real heat_matrix(nx,ny,nz)

      integer k_ice_bot(nx,ny)

      real grid_dz,zmax,zmin

c Internal.
      integer i,j,k,kk,k_ice_top,k_snow_cells,ice_ref

      real thickness

c Here I have assumed the grid increment in the z-direction is
c   uniform across the simulation domain.  This is NOT assumed
c   throughout the rest of the code (like in the heat transfer
c   solution programs).

c Assume there is a reference surface 70% above the bottom of the
c   simulation domain.  This is kind of like a water level
c   reference line, but it is not really that.

c Initialize the snow-ice matrix with "air" grid cells.

c Fill in the matrix with ice grid cells.

c Identify the water part of the simulation domain.  This will
c   be used to apply internal boundary conditions within the
c   simulation matrix.

c Add the snow depth to this 3D heat equation grid.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE INIT_HEAT_EQN (nx,ny,nz,nxm,nym,temp,temp_init,
     &  bndry_cond_bot,tempo,bndry_cond_top)

      implicit none

c Internal.
      integer i,j,k

c Past in and out.
      integer nx,ny,nz,nxm,nym

      real temp_init,bndry_cond_bot
      real temp(nx,ny,nz)
      real tempo(nx,ny,nz)
      real bndry_cond_top(nx,ny)

c Initial conditions (all grid cells, including the boundary
c   cells).  Note that TEMP will receive the fixed boundary
c   conditions below, and TEMPO will received them after the
c   time iterations start.

c Set fixed temperatures along the top boundary (all grid cells,
c   including the boundary cells).  Note that the corner grid
c   cells do not have to be defined; they are not used.

c Set fixed temperatures along the bottom boundary.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE INDICES_3D_TO_1D (nxy,li,lk,nx,ny,nz)

      implicit none

c Internal.
      integer i,k

c Past in and out.
      integer nx,ny,nz,nxy,li(nx),lk(nz)

c These are the working arrays for converting 3D indices to 1D.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE BUILD_GRID (nx,ii,nxm,ny,jj,nym,nz,kk,nzm,xmin,xmax,
     &  x,xc,dx,delx,ymin,ymax,y,yc,dy,dely,zmin,zmax,z,zc,dz,delz)

      implicit none

c Internal.
      integer i,j,k
      real ddx,ddy,ddz

c Past in and out.
      integer nx,ii,nxm,ny,jj,nym,nz,kk,nzm
      real xmin,xmax,x(nx),xc(nx),dx(nx),delx(nx)
      real ymin,ymax,y(ny),yc(ny),dy(ny),dely(ny)
      real zmin,zmax,z(nz),zc(nz),dz(nz),delz(nz)

c BUILD THE GRID.

c Number of shifted cells.

c These are the coordinates of the control volume walls.

c Coordinates of the control volume cell centers.

c These are the sizes of the control volumes in each direction.
c   See Figures 4.6 and 4.14 in Patankar.

c These are the distances between the centers of each control
c   volume.  See Figure 4.1 in Patankar.

c The harmonic mean interpolation factor.  See Eqn. 4.6 and Figure
c   4.1 in Patankar.  Note that fw(i) = 1-fe(i), fs(j) = 1-fn(j),
c   fb(k) = 1-ft(k).  I now build this directly into my aE, aW,
c   etc., calculation.  See that part of the code.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE TDMA (nz,nzm,temp_1d,at_1d,ab_1d,ap_1d,b_1d)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c Tri-Diagonal Matrix Algorithm (TDMA) solver for 1D problems:
c   M. Peric, IfS, Hamburg, 1995.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      implicit none

      integer nz,nzm,k

      real temp_1d(nz),at_1d(nz),ab_1d(nz),ap_1d(nz),b_1d(nz)
      real upr(nz),q(nz)

c upr(1), ab_1d(1), and q(1) need to be initialized as 0.0.

c Forward substitution.  Eqns. 5.10 and 5.11 in F&P.

c Backward substitution.  temp_1d(nm+1) comes in as a fixed
c   temperature boundary condition, so it has already been
c   initialized.  This is Eqn. 5.12 in F&P.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE SIP_3D (v_temp,nx,ny,nz,nxyz,nxm,nym,nzm,nxy,
     &  li,lk,v_aw,v_ae,v_as,v_an,v_ab,v_at,v_ap,v_b)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c SIP solver for 3D problems (see Sect. 5.3.4 and paper by Leister
c   and Peric (1994): M. Peric, IfS, Hamburg, 1995.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      implicit none

      integer i,j,k,ijk,nx,ny,nz,nxyz,maxit,l,nxm,nym,nzm,
     &  nxy,li(nx),lk(nz),ltest

      real resmax,alfa,p1,p2,p3,resl

      real v_aw(nxyz),v_ae(nxyz),v_as(nxyz),v_an(nxyz),
     &  v_ab(nxyz),v_at(nxyz),v_ap(nxyz),v_b(nxyz)

      real ue(nxyz),un(nxyz),ut(nxyz),res(nxyz),
     &  v_temp(nxyz),lb(nxyz),ls(nxyz),lw(nxyz),lpr(nxyz)

c Maximum iterations to get to a converged solution.

c Solution convergence requirement.

c Print interation convergence values: verbose if ltest = 1,
c   less verbose if ltest = 2, quiet if ltest = anything else.

c Alfa parameter used in the SIP SOLVER.
 
c Initialize these variables.
                   
c CALCULATE COEFFICIENTS OF [L] AND [U] MATRICES.

c CALCULATE RESIDUALS AND AUXILLIARY VECTOR; INNER ITERATIONS.

c CALCULATE CORRECTION AND UPDATE VARIABLES (BACKWARD SUBSTITUTION).

c Find the biggest residual value.  Here my convergence requirement
c   is that no change from one iteration to the next is greater
c   than some threshold.

c CHECK CONVERGENCE.

c END ITERATION LOOP.

      return
      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
