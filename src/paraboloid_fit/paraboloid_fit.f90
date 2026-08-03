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


 !!++++ A program for count the focal_length,theta and phi of front shower at observation location and relation with height of first interaction+++!!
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
      		  !if (EVNUM.EQ.126) then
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
	real(4),dimension(100) :: theta_motion,phi_motion,fitted_f_step,fitted_h_step
	integer(4) :: step_number,s
	character(20) :: Number_step_file
	real(4) ::theta_NLLS,phi_NLLS,f_NLLS,h_NLLS
	real(4) ::deltatheta_NLLS,deltaphi_NLLS,deltaf_NLLS,deltah_NLLS
	real(4),dimension(4,4):: A,A_inverse
	real(4),dimension(4):: B
	real(4) :: G,rund_theta_G,rund_phi_G,rund_f_G,rund_h_G

	R=0
	theta_motion=0
	phi_motion=0
	fitted_f_step=0
	theta_motion(1)=0.5
	phi_motion(1)=0.5
	step_number=2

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

	do s=1,20
	  if (ABS(theta_motion(step_number)-theta_motion(step_number-1)).LT.0.001) then
	  if (ABS(phi_motion(step_number)-phi_motion(step_number-1)).LT.0.001) then
	    exit
	  end if
	  end if
	  step_number=step_number+1
	  write(Number_step_file,*)step_number
	  !open(unit=5,file='7data/Output_Particle7Data_Event'//trim(adjustl(Number_event_file))//'_step'//trim(adjustl(Number_step_file)))
	  do p=1,P_E_counter
		X_motion(p)=X(p)+T(p)*c*sin(theta_motion(step_number-1))*cos(phi_motion(step_number-1))
		Y_motion(p)=Y(p)+T(p)*c*sin(theta_motion(step_number-1))*sin(phi_motion(step_number-1))
		Z_motion(p)=Z(p)+T(p)*c*cos(theta_motion(step_number-1))

		!write (5,*)X_motion(p),Y_motion(p),Z_motion(p),T(p),Type_p(p)
	  end do
	  !close(5)

	  !NLLS
	  theta_NLLS=theta_motion(step_number-1)
	  phi_NLLS=phi_motion(step_number-1)
	  f_NLLS=fitted_f_step(step_number-1)
	  h_NLLS=fitted_h_step(step_number-1)
	  deltatheta_NLLS=0.001
	  deltaphi_NLLS=0.001
	  deltaf_NLLS=100000
	  deltah_NLLS=10

	  do while (((deltatheta_NLLS**2)+(deltaphi_NLLS**2)+(deltaf_NLLS**2)+(deltah_NLLS**2))**0.5.GE.10)
	  theta_NLLS=theta_NLLS+deltatheta_NLLS
	  phi_NLLS=phi_NLLS+deltaphi_NLLS
	  f_NLLS=f_NLLS+deltaf_NLLS
	  h_NLLS=h_NLLS+deltah_NLLS
	!   write(*,*)theta_NLLS,phi_NLLS,f_NLLS,h_NLLS
	  if (theta_NLLS.GT.pi/3)then
	  	theta_NLLS=-0.01
	  	f_NLLS=100000
	  end if
	  if (theta_NLLS.LT.-pi/3)then
	  	theta_NLLS=0.01
	  	f_NLLS=100000
	  end if
	  if (f_NLLS.LT.0)then
	  	f_NLLS=100000
	  end if

	  A=0
	  A_inverse=0
	  B=0
	  do p=1,P_E_counter

	    A(1,1)=A(1,1)+rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(1,2)=A(1,2)+rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(1,3)=A(1,3)+rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(1,4)=A(1,4)+rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(2,1)=A(2,1)+rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(2,2)=A(2,2)+rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(2,3)=A(2,3)+rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(2,4)=A(2,4)+rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(3,1)=A(3,1)+rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(3,2)=A(3,2)+rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(3,3)=A(3,3)+rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(3,4)=A(3,4)+rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(4,1)=A(4,1)+rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(4,2)=A(4,2)+rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(4,3)=A(4,3)+rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    A(4,4)=A(4,4)+rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)

	    B(1)=B(1)+rund_theta_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    B(2)=B(2)+rund_phi_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    B(3)=B(3)+rund_f_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)
	    B(4)=B(4)+rund_h_G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)*&
	    G(X_motion(p),Y_motion(p),Z_motion(p),theta_NLLS,phi_NLLS,f_NLLS,h_NLLS)

	  end do

	  call inverse_matrix(A,A_inverse)

	  deltatheta_NLLS=-A_inverse(1,1)*B(1)-A_inverse(1,2)*B(2)-A_inverse(1,3)*B(3)-A_inverse(1,4)*B(4)
	  deltaphi_NLLS=-A_inverse(2,1)*B(1)-A_inverse(2,2)*B(2)-A_inverse(2,3)*B(3)-A_inverse(2,4)*B(4)
	  deltaf_NLLS=-A_inverse(3,1)*B(1)-A_inverse(3,2)*B(2)-A_inverse(3,3)*B(3)-A_inverse(3,4)*B(4)
	  deltah_NLLS=-A_inverse(4,1)*B(1)-A_inverse(4,2)*B(2)-A_inverse(4,3)*B(3)-A_inverse(4,4)*B(4)

	  deltatheta_NLLS=deltatheta_NLLS+abs(deltatheta_NLLS)/2
	  deltaphi_NLLS=deltaphi_NLLS+abs(deltaphi_NLLS)/2
	  deltaf_NLLS=deltaf_NLLS+abs(deltaf_NLLS)/2
	  deltah_NLLS=deltah_NLLS+abs(deltah_NLLS)/2

	  end do

	  theta_motion(step_number)=theta_NLLS
	  phi_motion(step_number)=phi_NLLS
	  fitted_f_step(step_number)=f_NLLS
	  fitted_h_step(step_number)=h_NLLS

	end do

	if (theta_motion(step_number).LT.0) then
	    theta_motion(step_number)=ABS(theta_motion(step_number))
	    phi_motion(step_number)=phi_motion(step_number)+pi
	end if

	theta_fit(EVNUM)=amod(theta_motion(step_number),2*pi)*180/pi
	phi_fit(EVNUM)=(amod(amod(phi_motion(step_number),2*pi)+(2*pi),2*pi)*180/pi)-180
	f_fit(EVNUM)=fitted_f_step(step_number)

	masafat=(height_first_int(EVNUM)-height_OBS(RUNUM))/cos(theta(EVNUM))

	write (2,*) theta_fit(EVNUM),phi_fit(EVNUM),f_fit(EVNUM),fitted_h_step(step_number)&
	,theta(EVNUM)*180/pi,phi(EVNUM)*180/pi,&
	ABS((theta_fit(EVNUM))-(theta(EVNUM)*180/pi)),ABS((phi_fit(EVNUM))-(phi(EVNUM)*180/pi)),&
	Type_p_primary_id(EVNUM),energy_primary(EVNUM)

end subroutine



		        !!++++ 	A subroutine for inverting the 4×4 matrix ++++!!
					!!++++++++++++++!!

subroutine inverse_matrix (A,B)
	implicit none

    !! Performs a direct calculation of the inverse of a 4×4 matrix.
    real(4),dimension(4,4) :: A   !! Matrix
    real(4),dimension(4,4) :: B   !! Inverse matrix
    real(4) :: detinv

    !!Calculate the inverse determinant of the matrix
    detinv = &
      1/(A(1,1)*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))&
       - A(1,2)*(A(2,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))&
       + A(1,3)*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))&
       - A(1,4)*(A(2,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(2,2)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))+A(2,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))))

    ! Calculate the inverse of the matrix
    B(1,1) = detinv*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))
    B(2,1) = detinv*(A(2,1)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(2,3)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(2,4)*(A(3,3)*A(4,1)-A(3,1)*A(4,3)))
    B(3,1) = detinv*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))
    B(4,1) = detinv*(A(2,1)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))+A(2,2)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))+A(2,3)*(A(3,2)*A(4,1)-A(3,1)*A(4,2)))
    B(1,2) = detinv*(A(1,2)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(1,3)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(1,4)*(A(3,3)*A(4,2)-A(3,2)*A(4,3)))
    B(2,2) = detinv*(A(1,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(1,3)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(1,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))
    B(3,2) = detinv*(A(1,1)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(1,2)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(1,4)*(A(3,2)*A(4,1)-A(3,1)*A(4,2)))
    B(4,2) = detinv*(A(1,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(1,2)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))+A(1,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))
    B(1,3) = detinv*(A(1,2)*(A(2,3)*A(4,4)-A(2,4)*A(4,3))+A(1,3)*(A(2,4)*A(4,2)-A(2,2)*A(4,4))+A(1,4)*(A(2,2)*A(4,3)-A(2,3)*A(4,2)))
    B(2,3) = detinv*(A(1,1)*(A(2,4)*A(4,3)-A(2,3)*A(4,4))+A(1,3)*(A(2,1)*A(4,4)-A(2,4)*A(4,1))+A(1,4)*(A(2,3)*A(4,1)-A(2,1)*A(4,3)))
    B(3,3) = detinv*(A(1,1)*(A(2,2)*A(4,4)-A(2,4)*A(4,2))+A(1,2)*(A(2,4)*A(4,1)-A(2,1)*A(4,4))+A(1,4)*(A(2,1)*A(4,2)-A(2,2)*A(4,1)))
    B(4,3) = detinv*(A(1,1)*(A(2,3)*A(4,2)-A(2,2)*A(4,3))+A(1,2)*(A(2,1)*A(4,3)-A(2,3)*A(4,1))+A(1,3)*(A(2,2)*A(4,1)-A(2,1)*A(4,2)))
    B(1,4) = detinv*(A(1,2)*(A(2,4)*A(3,3)-A(2,3)*A(3,4))+A(1,3)*(A(2,2)*A(3,4)-A(2,4)*A(3,2))+A(1,4)*(A(2,3)*A(3,2)-A(2,2)*A(3,3)))
    B(2,4) = detinv*(A(1,1)*(A(2,3)*A(3,4)-A(2,4)*A(3,3))+A(1,3)*(A(2,4)*A(3,1)-A(2,1)*A(3,4))+A(1,4)*(A(2,1)*A(3,3)-A(2,3)*A(3,1)))
    B(3,4) = detinv*(A(1,1)*(A(2,4)*A(3,2)-A(2,2)*A(3,4))+A(1,2)*(A(2,1)*A(3,4)-A(2,4)*A(3,1))+A(1,4)*(A(2,2)*A(3,1)-A(2,1)*A(3,2)))
    B(4,4) = detinv*(A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))+A(1,2)*(A(2,3)*A(3,1)-A(2,1)*&
    A(3,3))+A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1)))

end subroutine

                         !!+++++  The rotated Paraboloid function with the theta, Phi, f and h parameters ++++!!
					                  !!++++++++++++++!!

real function G(x,y,z,theta,phi,f,h)
	implicit none

	real(4) :: x,y,z,theta,phi,f,h,ixe,vay

	ixe=cos(theta)*sin(phi)*y+cos(theta)*cos(phi)*x-sin(theta)*z
	vay=cos(phi)*y-sin(phi)*x

	G=z+sin(theta)*ixe-(cos(theta)/(4*f))*(ixe**2+vay**2)-cos(theta)*h

end




                         !!+++++  Derivative of the rotated Paraboloid function relative to the theta parameter ++++!!
					                  !!++++++++++++++!!

real function rund_theta_G(x,y,z,theta,phi,f,h)
	implicit none

	real(4) :: x,y,z,theta,phi,f,h,ixe,vay,rund_theta_ixe

	ixe=cos(theta)*sin(phi)*y+cos(theta)*cos(phi)*x-sin(theta)*z
	vay=cos(phi)*y-sin(phi)*x
	rund_theta_ixe=-sin(theta)*sin(phi)*y-sin(theta)*cos(phi)*x-cos(theta)*z

	rund_theta_G=cos(theta)*ixe+sin(theta)*rund_theta_ixe+(sin(theta)/(4*f))*(ixe**2+vay**2)&
	-(cos(theta)/(4*f))*(2*ixe*rund_theta_ixe)+sin(theta)*h


end

                         !!+++++  Derivative of the rotated Paraboloid function relative to the phi parameter ++++!!
					                  !!++++++++++++++!!

real function rund_phi_G(x,y,z,theta,phi,f,h)
	implicit none

	real(4) :: x,y,z,theta,phi,f,h,ixe,vay,rund_phi_ixe,rund_phi_vay

	ixe=cos(theta)*sin(phi)*y+cos(theta)*cos(phi)*x-sin(theta)*z
	vay=cos(phi)*y-sin(phi)*x
	rund_phi_ixe=cos(theta)*cos(phi)*y-cos(theta)*sin(phi)*x
	rund_phi_vay=-sin(phi)*y-cos(phi)*x

	rund_phi_G=sin(theta)*rund_phi_ixe-(cos(theta)/(4*f))*(2*ixe*rund_phi_ixe+2*vay*rund_phi_vay)

end


                         !!+++++  Derivative of the rotated Paraboloid function relative to the f parameter ++++!!
					                  !!++++++++++++++!!

real function rund_f_G(x,y,z,theta,phi,f,h)
	implicit none

	real(4) :: x,y,z,theta,phi,f,h,ixe,vay

	ixe=cos(theta)*sin(phi)*y+cos(theta)*cos(phi)*x-sin(theta)*z
	vay=cos(phi)*y-sin(phi)*x

	rund_f_G=(cos(theta)/(4*(f**2)))*(ixe**2+vay**2)

end


                         !!+++++  Derivative of the rotational parabolic function relative to the h parameter ++++!!
					                  !!++++++++++++++!!

real function rund_h_G(x,y,z,theta,phi,f,h)
	implicit none

	real(4) :: x,y,z,theta,phi,f,h

	rund_h_G=-cos(theta)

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







