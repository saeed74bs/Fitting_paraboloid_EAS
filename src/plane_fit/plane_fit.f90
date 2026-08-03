MODULE variables
	
	real (4),parameter :: pi = 3.141592856
	real (4),parameter :: c = 29.9792458  !(cm/nsec)
		
	integer(8),dimension(:),allocatable :: long_s, P_data_s
	real(4) :: bowl(5733),hand(273)
	
	integer(4) :: RUNUM
	integer(4),dimension(:),allocatable ::OBS_level
	real(4),dimension(:),allocatable :: height_OBS
	
	
	integer(4) :: EVNUM	
	integer(4),dimension(:),allocatable :: Type_p_primary_id
	real(4),dimension(:),allocatable :: energy_primary
	real(4),dimension(:),allocatable :: start_depth
	real(4),dimension(:),allocatable :: height_first_int
	real(4),dimension(:),allocatable :: theta
	real(4),dimension(:),allocatable :: phi
	character(20),dimension(:),allocatable ::event_file_name
	
	integer(8) ::P_E_counter	
	character(4),dimension(:),allocatable ::Type_p
	real(4),dimension(:),allocatable :: Px,Py,Pz,X,Y,Z,T
	
	integer(8),dimension(:),allocatable ::NUM_photon
	integer(8),dimension(:),allocatable ::NUM_electron_positron
	integer(8),dimension(:),allocatable ::NUM_hadron
	integer(8),dimension(:),allocatable ::NUM_muon
	integer(8),dimension(:),allocatable ::NUM_particle
	
	real(4),dimension(:),allocatable :: f_fit,theta_fit,phi_fit
	
	integer(4),dimension(:),allocatable ::No_event_per_Run
	
	real(4),dimension(:),allocatable :: R,X_motion,Y_motion,Z_motion
	
	
end module


 !!++++ A program for count theta and phi of front shower at observation location  with plane front approximation +++!!
                        !++++++++++++++++++++++!
program focal_length_shower
	use variables
	implicit none
	
	
	call allocation
	
	open(unit=1,file='info')
	open(unit=2,file='output.ods')
		
	call binary_read('list.txt')
		
	close(1)
	close(2)
		
	
	call de_allocation
       	      		      		        	 
end


		      !!++++ A subroutine for reading binary file ++++!!
		 		  !! +++++++++++++++++++!!

subroutine  binary_read(list)
	use variables
	implicit none
	
	character (8) :: list
	character (120) :: Address,FileName
	integer(4) ::w_Address,w_FileName,RunEnd,word,N_header,n
	integer(8) :: delta
			
	!write(*,*) list	
	open(3,file=list,status='old')	
	read(3,'(a120)')Address
	!write(*,*) Address	
	w_Address=index(Address,' ')-1
	do while (2.GT.1)	
	read(3,'(a80)')FileName
	!write(*,*) FileName	
	w_FileName=index(FileName,' ')-1
	if (w_FileName.LT.1) then
	  exit
	end if  
	open(unit=4,file=Address(1:w_Address)//FileName(1:w_FileName),status='old',form='UNFORMATTED')
	RunEnd=0
	DO WHILE (RunEnd.LE.0)
		READ(unit=4) bowl
		do N_header=1,21
		  do word=1,273
		    n=(N_header-1)*273+word
		    hand(word)=bowl(n)
		  end do	
		
		 !subblock run header!
      		IF (hand(1).GE.211284.0.AND.hand(1).LE.211286.0) THEN 
         	  RUNUM=int(hand(2))
         	  OBS_level(RUNUM)=int(hand(5))
         	  height_OBS(RUNUM)=hand(5+OBS_level(RUNUM)) !(cm)
         	  write(1,*) height_OBS(RUNUM)         	  
         	  EVNUM=0         	           	  
      		        		           	         	 
         	
         	!subblock event header!
      		else IF (hand(1).GE.217432.0.AND.hand(1).LE.217434.0) THEN      		 
      		  EVNUM=int(hand(2))      		       		     		 
      		  P_E_counter=0 
      		  Type_p=''
      		  Px=0
	          Py=0
	          Pz=0
	          X=0
	          Y=0
	          Z=0  
	          T=0 	     	           
                  event_file_name(EVNUM)=FileName(2:w_FileName)
                  call event_header
                  write(1,*)
                  write(1,'(A4,I4)') 'EVENT',EVNUM                                                  		   
      		  
      		  
      		!subblock longitudinal data!
      		else IF (hand(1).GE.52814.0.AND.hand(1).LE.52816.0) THEN
      		  long_s(EVNUM)=long_s(EVNUM)+1
      		  
      		  
      		  !subblock event end!
      		else IF (hand(1).GE.3396.0.AND.hand(1).LE.3398.0) THEN
      		  call event_end_header
      		  write (*,*) EVNUM
      		  !if (EVNUM.EQ.211) then      		       		  
      		  call Output_measurment_direct_event
      		  !end if
      		  delta = NUM_particle(EVNUM)-NUM_photon(EVNUM)-P_E_counter
      		  write (1,'(A63,I4,A5,I8)') 'The number of Particle have non-standard reaching time in event',EVNUM,' is :',delta
      		  write (1,'(A11)',advance='no') 'theta is : '
      		  write (1,*) theta(EVNUM)*180/3.14
      		  write (1,'(A9)',advance='no') 'phi is : '
      		  write (1,*) phi(EVNUM)*180/3.14
      		  write (1,'(A12)',advance='no') 'height is : '
      		  write (1,*) height_first_int(EVNUM)
      		  
      		!subblock run end!
      		else IF (hand(1).GE.3300.0.AND.hand(1).LE.3302.0) THEN
      		      	No_event_per_Run(RUNUM)=int(hand(3))		
      			RunEnd=1
      		
      		!subblock particle data!
      		else
      		  P_data_s(EVNUM)=P_data_s(EVNUM)+1
      		  call particle_data_header
      		end if  
      		end do
      	end do
      	close(4)
	end do
	close(3)
end subroutine


		!!++++ 	A subroutine for reading event header SubBlock ++++!
				!!++++++++++++++!!
				
subroutine event_header
	use variables
	implicit none
	
	Type_p_primary_id(EVNUM)=int(hand(3))
	energy_primary(EVNUM)=hand(4)  !(GeV)
	start_depth(EVNUM)=hand(5)  !(g/cm**2)
	height_first_int(EVNUM)=hand(7)  !(cm)
	theta(EVNUM)=hand(11)   !(zenith angle in radian)
	phi(EVNUM)=hand(12)     !(azimuth angle in radian)
	
	
	
end subroutine


		!!++++ 	A subroutine for reading long header SubBlock ++++!!	
					!!++++++++++++++!!			
	
subroutine long_header
	use variables
	implicit none
	
end subroutine	
		
		
		!!++++  A subroutine for reading particle data header SubBlock ++++!!	
					!!++++++++++++++!!			 

subroutine particle_data_header
	use variables
	implicit none
	
	integer(4) :: j
	
	do j=1,39
	  if((int(hand(7*(j-1)+1)/1000) .NE.75) .and. (int(hand(7*(j-1)+1)/1000) .NE.76)) then
	  if((int(hand(7*(j-1)+1)/1000) .NE.0))then
	  if((int(hand(7*(j-1)+1)/1000) .NE.1))then
	  if(hand(7*(j-1)+7) .GT.0.01)then
	  P_E_counter=P_E_counter+1
	  if((int(hand(7*(j-1)+1)/1000)).EQ.1)then
	    Type_p(P_E_counter)='Gam'
	  else if ((int(hand(7*(j-1)+1)/1000)).EQ.2)then
	    Type_p(P_E_counter)='+e'
	  else if ((int(hand(7*(j-1)+1)/1000)).EQ.3)then 
	    Type_p(P_E_counter)='-e'
	  else if ((int(hand(7*(j-1)+1)/1000)).EQ.5)then 
	    Type_p(P_E_counter)='+Mu'
	  else if ((int(hand(7*(j-1)+1)/1000)).EQ.6)then 
	    Type_p(P_E_counter)='-Mu'
	  else
	    Type_p(P_E_counter)='Oth'
	  end if
	  Px(P_E_counter)=hand(7*(j-1)+2)		!(GeV/c)	 
	  Py(P_E_counter)=hand(7*(j-1)+3)		!(GeV/c)		
	  Pz(P_E_counter)=hand(7*(j-1)+4)		!(GeV/c)
	  X(P_E_counter)=hand(7*(j-1)+5)		!(cm)
	  Y(P_E_counter)=hand(7*(j-1)+6)		!(cm)	  
	  T(P_E_counter)=hand(7*(j-1)+7)		!(nsec) 
	  end if
	  end if
	  end if
	  end if 
	end do  
	
end subroutine


		!!++++ 	A subroutine for reading event end header SubBlock ++++!
				!!++++++++++++++!!
				
subroutine event_end_header
	use variables
	implicit none
	
	NUM_photon(EVNUM)=hand(3)
	NUM_electron_positron(EVNUM)=hand(4)
	NUM_hadron(EVNUM)=hand(5)
	NUM_muon(EVNUM)=hand(6)
	NUM_particle(EVNUM)=hand(7)
	
	
end subroutine


		!!++++ 	A subroutine for outputing 7 Data of particle_shower and measure direct of shower ++++!!	
					!!++++++++++++++!!			
	
subroutine Output_measurment_direct_event
	use variables
	implicit none
	
	integer(8) :: p
	character(20) :: Number_event_file
	real (4) :: T_core,masafat
	integer(8),dimension(1) :: minloc_R
	real(4) ::theta_NLLS,phi_NLLS
	real(4) ::deltatheta_NLLS,deltaphi_NLLS
	real(4),dimension(2,2):: A,A_inverse
	real(4),dimension(2):: B
	real(4) :: G,rund_theta_G,rund_phi_G
	
	R=0
	
	write(Number_event_file,*)EVNUM
	
	!open(unit=5,file='7data/Output_Particle7Data_Event'//trim(adjustl(Number_event_file))//'_step1')
	!do p=1,P_E_counter		 
		!write (5,*)X(p),Y(p),Z(p),T(p),Type_p(p)
	!end do
	!close(5)
		
	
	!open(unit=5,file='7data/Output_Particle7Data_Event'//trim(adjustl(Number_event_file))//'_step2')
	do p=1,P_E_counter
		R(p)=(X(p)**2+Y(p)**2)**0.5	
	end do
	minloc_R=minloc(R(1:P_E_counter))
	T_core=T(minloc_R(1))
	do p=1,P_E_counter
		T(p)=T(p)-T_core	
	end do
	do p=1,P_E_counter		 
		!write (5,*)X(p),Y(p),Z(p),T(p),Type_p(p)
	end do
	!close(5)
	
	
	  !NLLS
	  theta_NLLS=0
	  phi_NLLS=0
	  deltatheta_NLLS=0.001
	  deltaphi_NLLS=0.001
	  
	  do while (((deltatheta_NLLS**2)+(deltaphi_NLLS**2))**0.5.GE.0.0001)
	  theta_NLLS=theta_NLLS+deltatheta_NLLS
	  phi_NLLS=phi_NLLS+deltaphi_NLLS
	!   write(*,*)theta_NLLS,phi_NLLS
	  if (theta_NLLS.GT.pi/3)then
	  	theta_NLLS=-0.001
	  end if
	  if (theta_NLLS.LT.-pi/3)then
	  	theta_NLLS=0.001
	  end if		
	  
	  A=0
	  A_inverse=0
	  B=0
	  do p=1,P_E_counter
	  
	    A(1,1)=A(1,1)+rund_theta_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)*&
	    rund_theta_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)
	    A(1,2)=A(1,2)+rund_theta_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)*&
	    rund_phi_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)
	    A(2,1)=A(2,1)+rund_phi_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)*&
	    rund_theta_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)
	    A(2,2)=A(2,2)+rund_phi_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)*&
	    rund_phi_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)
	    
	    B(1)=B(1)+rund_theta_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)*&
	    G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)
	    B(2)=B(2)+rund_phi_G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)*&
	    G(T(p),X(p),Y(p),theta_NLLS,phi_NLLS)
	  
	  end do
	  
	  call inverse_matrix(A,A_inverse)
	  
	  deltatheta_NLLS=-A_inverse(1,1)*B(1)-A_inverse(1,2)*B(2)
	  deltaphi_NLLS=-A_inverse(2,1)*B(1)-A_inverse(2,2)*B(2)
	  
	  deltatheta_NLLS=deltatheta_NLLS+abs(deltatheta_NLLS)/2
	  deltaphi_NLLS=deltaphi_NLLS+abs(deltaphi_NLLS)/2
	  
	  end do
	
	if (theta_NLLS.LT.0) then
	    theta_NLLS=ABS(theta_NLLS)
	    phi_NLLS=phi_NLLS+pi
	end if
		
	theta_fit(EVNUM)=amod(theta_NLLS,2*pi)*180/pi
	phi_fit(EVNUM)=(amod(amod(phi_NLLS,2*pi)+(2*pi),2*pi)*180/pi)-180
	
	masafat=(height_first_int(EVNUM)-height_OBS(RUNUM))/cos(theta(EVNUM))
	
	write (2,*) theta_fit(EVNUM),phi_fit(EVNUM)&
	,theta(EVNUM)*180/pi,phi(EVNUM)*180/pi,&
	ABS((theta_fit(EVNUM))-(theta(EVNUM)*180/pi)),ABS((phi_fit(EVNUM))-(phi(EVNUM)*180/pi)),&
	Type_p_primary_id(EVNUM),energy_primary(EVNUM)
	
end subroutine



		        !!++++ 	A subroutine for inverting the 4×4 matrix ++++!!	
					!!++++++++++++++!!			
	
subroutine inverse_matrix (A,B)
	implicit none
	
    !! Performs a direct calculation of the inverse of a 4×4 matrix.
    real(4),dimension(2,2) :: A   !! Matrix
    real(4),dimension(2,2) :: B   !! Inverse matrix
    real(4) :: detinv

    !!Calculate the inverse determinant of the matrix
    detinv = &
      1/(A(1,1)*A(2,2)-A(1,2)*A(2,1))
    
    ! Calculate the inverse of the matrix
    B(1,1) = detinv*A(2,2)
    B(2,1) = -detinv*A(2,1)
    B(1,2) = -detinv*A(1,2)
    B(2,2) = detinv*A(1,1)
	
end subroutine

                         !!+++++  The rotated Paraboloid function with the theta, Phi, f and h parameters ++++!!	
					                  !!++++++++++++++!!
					                  
real function G(t,x,y,theta,phi)
	implicit none 					                  
	
	real(4) :: t,x,y,theta,phi
	real (4),parameter :: c = 29.9792458  !(cm/nsec)
	
	
	G=t+(1/c)*(x*sin(theta)*cos(phi)+y*sin(theta)*sin(phi))

end




                         !!+++++  Derivative of the rotated Paraboloid function relative to the theta parameter ++++!!	
					                  !!++++++++++++++!!
					                  
real function rund_theta_G(t,x,y,theta,phi)
	implicit none 					                  
	
	real(4) :: t,x,y,theta,phi
	real (4),parameter :: c = 29.9792458  !(cm/nsec)
	
	rund_theta_G=(1/c)*(x*cos(theta)*cos(phi)+y*cos(theta)*sin(phi))
	

end

                         !!+++++  Derivative of the rotated Paraboloid function relative to the phi parameter ++++!!	
					                  !!++++++++++++++!!
					                  
real function rund_phi_G(t,x,y,theta,phi)
	implicit none 					                  
	
	real(4) :: t,x,y,theta,phi
	real (4),parameter :: c = 29.9792458  !(cm/nsec)
	
	rund_phi_G=(1/c)*(-x*sin(theta)*sin(phi)+y*sin(theta)*cos(phi))

end




		     !!++++ A subroutine for allocate the arrays in the module ++++!!	
					!!++++++++++++++!!			
	
subroutine allocation
	use variables
	implicit none
	
	integer(4) :: digite
	
	allocate(long_s(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of long_s()'
        long_s = 0        
        allocate(P_data_s(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of P_data_s()'
        P_data_s = 0
        
        !run
        allocate(OBS_level(300), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of OBS_level()'
        OBS_level = 0        
        allocate(height_OBS(300), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of height_OBS()'
        height_OBS = 0
        
        !event
        allocate(Type_p_primary_id(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Type_p_primary_id()'
        Type_p_primary_id = 0        
        allocate(energy_primary(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of energy_primary()'
        energy_primary = 0        
        allocate(start_depth(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of start_depth()'
        start_depth = 0        
        allocate(height_first_int(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of height_first_int()'
        height_first_int = 0                      
        allocate(theta(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of theta()'
        theta = 0        
        allocate(phi(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of phi()'
        phi = 0
        allocate(event_file_name(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of event_file_name()'        
        
        !particle data
        allocate(Type_p(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Type_p()'
                
        allocate(Px(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Px()'
        Px = 0        
        allocate(Py(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Py()'
        Py = 0        
        allocate(Pz(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Pz()'
        Pz = 0        
        allocate(X(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of X()'
        X = 0        
        allocate(Y(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Y()'
        Y = 0 
        allocate(Z(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Z()'
        Z = 0       
        allocate(T(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of T()'
        T = 0
        
        !event end
        allocate(NUM_photon(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of NUM_photon()'
        NUM_photon = 0        
        allocate(NUM_electron_positron(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of NUM_electron_positron()'
        NUM_electron_positron = 0        
        allocate(NUM_hadron(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of NUM_hadron()'
        NUM_hadron = 0       
        allocate(NUM_muon(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of NUM_muon()'
        NUM_muon = 0        
        allocate(NUM_particle(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of NUM_particle()'
        NUM_particle = 0
        
        !fitting
        allocate(f_fit(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of f_fit()'
        f_fit = 0
        allocate(theta_fit(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of theta_fit()'
        theta_fit = 0
        allocate(phi_fit(1000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of phi_fit()'
        phi_fit = 0
        
        !runend
        allocate(No_event_per_Run(300), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of No_event_per_Run()'
        No_event_per_Run = 0
        !output subroutine
        allocate(R(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of R()'
        R = 0
        allocate(X_motion(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of X_motion()'
        X_motion = 0
        allocate(Y_motion(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Y_motion()'
        Y_motion = 0
        allocate(Z_motion(50000000), stat=digite)
	if(digite.ne.0) stop 'problem in allocation of Z_motion()'
        Z_motion = 0
        
	
end subroutine
	

		     !!++++ A subroutine for deallocate the arrays in the module ++++!!	
					!!++++++++++++++!!			
	
subroutine de_allocation
	use variables
	implicit none
	
	deallocate(long_s)
	deallocate(P_data_s)
	deallocate(OBS_level)
	deallocate(height_OBS)
	deallocate(Type_p_primary_id)
	deallocate(energy_primary)
	deallocate(start_depth)
	deallocate(height_first_int)
	deallocate(theta)
	deallocate(phi)
	deallocate(event_file_name)
	deallocate(Type_p)
	deallocate(Px)
	deallocate(Py)
	deallocate(Pz)
	deallocate(X)
	deallocate(Y)
	deallocate(Z)
	deallocate(T)
	deallocate(NUM_photon)
	deallocate(NUM_electron_positron)
	deallocate(NUM_hadron)
	deallocate(NUM_muon)
	deallocate(NUM_particle)
	deallocate(f_fit)
	deallocate(theta_fit)
	deallocate(phi_fit)
	deallocate(No_event_per_Run)
	deallocate(R)
	deallocate(X_motion)
	deallocate(Y_motion)
	deallocate(Z_motion)
	
end subroutine







