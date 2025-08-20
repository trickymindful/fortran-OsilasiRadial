PROGRAM MAIN
    IMPLICIT NONE
    REAL*8,ALLOCATABLE              :: VIN(:),VINS(:),VOUS(:),VINST(:),KS(:)
    REAL*8,ALLOCATABLE              :: F(:),FT(:),V0(:)
    REAL*8,PARAMETER                :: G=1.323790281083862D-12,MS=1.1154605324408694D15,PI=2.D0*ASIN(1.D0),RS=1D3
    REAL*8,EXTERNAL                 :: RHO
    REAL*8                          :: R0,P0,M0,NU0,U0,W0,RB,OM2,NUN,P0S
    INTEGER                         :: NV,NH,NVT,MODE,I,J,NKS,EOI,P0I,PRI
    CHARACTER(LEN=8),ALLOCATABLE    :: EOS(:),PR(:)
    CHARACTER(LEN=*),PARAMETER      :: FILEPLACE="data/"
    CHARACTER(LEN=30)               :: FILENAME
    CHARACTER(LEN=8)                :: CI

!   PARAMETER(STRING)

    ALLOCATE(EOS(7),PR(2))

    EOS(1)="1"
    EOS(2)="2"
    EOS(3)="3"
    EOS(4)="4"
    EOS(5)="5"
    EOS(6)="6"
    EOS(7)="7"

    PR(1)="0D0"
    PR(2)="1D0"

DO EOI=1,7
 DO PRI=1,2

!   OPEN FILE

    FILENAME="pulsation(EOS="//TRIM(EOS(EOI))//",PR="//TRIM(PR(PRI))//").dat"
    OPEN(UNIT=10,ACTION="WRITE",STATUS="REPLACE",FILE=FILEPLACE//TRIM(FILENAME))

!   ALLOCATE

    NV=6
    NVT=2
    NKS=2
    NH=100
    ALLOCATE(VIN(NV+NVT),VINS(NV+NVT),VOUS(NV+NVT),VINST(3),KS(NKS))
    ALLOCATE(F(NV-1),FT(4),V0(NV))

!   PARAMETER(REAL)

    WRITE(CI,"(I1)") LEN(TRIM(EOS(EOI)))
    READ(EOS(EOI),"(F"//TRIM(CI)//".0)") KS(1)

    WRITE(CI,"(I1)") LEN(TRIM(PR(PRI)))
    READ(PR(PRI),"(F"//TRIM(CI)//".0)") KS(2)

!   MULAI LOOP

    P0S=0.D0

    P0I=1000
    DO J=1,P0I

10      P0S=P0S+1
        IF (RHO(P0S,NKS,KS)<0) THEN
	    WRITE(*,*) "energy density is negative !!"
	    GOTO 10
	END IF

!   NILAI VARIABEL MULA2 UNTUK MODE 1

        R0=1.D-16
        P0=P0S
        M0=0.D0
        NU0=1.D0        ! TEBAKAN
        U0=0.D0         ! TEBAKAN
        W0=1.D0         ! TEBAKAN
        RB=1.D-16       ! TEBAKAN
        OM2=-1000.D0    ! TEBAKAN

!   CARI RB

        MODE=1

        VIN=[R0,P0,M0,NU0,U0,W0,RB,OM2]
        CALL EVAL(MODE,NH,NV,NVT,VIN,NKS,KS,VINS,VOUS)

!   CARI NU0

        DO I=1,2
            NUN=LOG(1-2*VOUS(3)*MS*G/(VINS(7)*RS))/2
            VINS(4)=NUN-VOUS(4)+VINS(4)
            CALL RUNGEKUTTA(NH,NV,NVT,VINS,NKS,KS,VOUS)
        END DO

!   CARI U0 DAN W0

        V0(:)=[R0,P0,M0,VINS(4),U0,W0]
        CALL FUNCT(OM2,NV,V0,NKS,KS,F,FT)
        VINS(5)=FT(1)
        VINS(6)=FT(2)

!   CARI OM2

        MODE=2

        CALL EVAL(MODE,NH,NV,NVT,VINS,NKS,KS,VINS,VOUS)
        VINST(1)=VINS(8)
        VINS(8)=VINS(8)+1.D-9

        CALL EVAL(MODE,NH,NV,NVT,VINS,NKS,KS,VINS,VOUS)
        VINST(2)=VINS(8)
        VINS(8)=VINS(8)+1.D-9

        CALL EVAL(MODE,NH,NV,NVT,VINS,NKS,KS,VINS,VOUS)
        VINST(3)=VINS(8)

!   WRITE DATA

!       WRITE(*,*)   P0,RHO0          ,RB     ,MB     ,OM2(1)  ,OM2(2)  ,OM2(3)
        WRITE(*,*)   P0,RHO(P0,NKS,KS),VINS(7),VOUS(3),VINST(1),VINST(2),VINST(3)
        WRITE(10,*)  P0,RHO(P0,NKS,KS),VINS(7),VOUS(3),VINST(1),VINST(2),VINST(3)

    END DO

    DEALLOCATE(VIN,VINS,VOUS,VINST,F,FT,V0,KS)
    CLOSE(10)

 END DO
END DO

    DEALLOCATE(EOS)
    DEALLOCATE(PR)

END PROGRAM

SUBROUTINE EVAL(MODE_,NH_,NV_,NVT_,VINT_,NKS_,KS_,VINS_,VOUS_)
    IMPLICIT NONE
    INTEGER,INTENT(IN)  :: MODE_,NH_,NV_,NVT_,NKS_
    REAL*8,INTENT(IN)   :: VINT_(NV_+NVT_),KS_(NKS_)
    REAL*8,INTENT(OUT)  :: VINS_(NV_+NVT_),VOUS_(NV_+NVT_)
    REAL*8,ALLOCATABLE  :: WIN(:,:),VIN(:),VOU(:),KS(:)
    REAL*8              :: STEP
    INTEGER             :: MODE,MODEX,MODEY,NV,NVT,NH,NKS

!   DUMMY VARIABLE

    MODE=MODE_
    NV=NV_
    NVT=NVT_
    NH=NH_
    NKS=NKS_

    ALLOCATE(WIN(2,2),KS(NKS))
    ALLOCATE(VIN(NV+NVT),VOU(NV+NVT))

    VIN=VINT_
    KS=KS_

!   ANALISA MODE

    IF (MODE==1) THEN
        MODEX=NV+1    ! RB
        MODEY=NV+1    ! RHO
        STEP=1.D0     ! STEP RADIUS
    ELSEIF (MODE==2) THEN
        MODEX=NV+2    ! OM2
        MODEY=NV+2    ! DP
        STEP=100.D0   ! STEP EIGEN
    END IF

    WIN(1,1)=VIN(MODEX)

!   KECILKAN STEP

    STEP=STEP*10.D0
10  STEP=STEP*0.1D0

!   ANALISA AKAR

    VIN(MODEX)=WIN(1,1)
    CALL RUNGEKUTTA(NH,NV,NVT,VIN,NKS,KS,VOU)
    WIN(1,2)=VOU(MODEY)

    DO

        WIN(1,:)=[VIN(MODEX),VOU(MODEY)]

        WIN(2,1)=WIN(1,1)+STEP
        VIN(MODEX)=WIN(2,1)
        CALL RUNGEKUTTA(NH,NV,NVT,VIN,NKS,KS,VOU)
        WIN(2,2)=VOU(MODEY)

        WIN(2,:)=[VIN(MODEX),VOU(MODEY)]

!        WRITE(*,*) MODE,VIN(MODEX),VOU(MODEY)

!        IF (MODE==1) THEN
!            IF (WIN(1,2)*WIN(2,2)<0 .OR. WIN(1,2)-WIN(2,2)<0 .OR. ISNAN(WIN(2,2))) GOTO 10
!        ELSEIF (MODE==2) THEN
!            IF (WIN(1,2)*WIN(2,2)<0 .OR. ISNAN(WIN(2,2))) GOTO 10
!        END IF

        IF (WIN(1,2)*WIN(2,2)<0 .OR. ISNAN(WIN(2,2))) GOTO 10

        IF (WIN(1,1)==WIN(2,1) .AND. WIN(1,2)==WIN(2,2) .OR. ABS(WIN(2,2))==0) EXIT

    END DO

    VINS_=VIN
    VOUS_=VOU

    DEALLOCATE(WIN,VIN,VOU,KS)

    RETURN
END SUBROUTINE

SUBROUTINE RUNGEKUTTA(NH_,NV_,NVT_,VIN_,NKS_,KS_,VOU_)
    IMPLICIT NONE
    INTEGER,INTENT(IN)  :: NH_,NV_,NVT_,NKS_
    REAL*8,INTENT(IN)   :: VIN_(NV_+NVT_),KS_(NKS_)
    REAL*8,INTENT(OUT)  :: VOU_(NV_+NVT_)
    REAL*8,ALLOCATABLE  :: K(:,:),V(:),VS(:),F(:),FT(:),KS(:)
    REAL*8              :: H,RB,A,OM2
    INTEGER             :: NV,NH,I,J,L,NKS

!   BANYAK KONSTANTA DAN VARIABEL
    NKS=NKS_
    NV=NV_

!   BANYAK STEP RADIUS
    NH=NH_

!   ALLOCATE
    ALLOCATE(K(0:4,NV-1),V(NV),VS(NV),F(NV-1),FT(4),KS(NKS))

    KS=KS_

!   VARIABEL TEBAKAN
    RB=VIN_(NV+1)
    OM2=VIN_(NV+2)

!   SYARAT AWAL
    DO J=1,NV
        V(J)=VIN_(J)
    END DO

!   STEP
    H=(RB-V(1))/REAL(NH,8)

!   RUNGE-KUTTA

    K(0,:)=0.D0

    DO I=0,NH-1

!       CALCULATE K

        DO L=1,4

            IF (L==1) THEN
                A=0.D0
            ELSEIF (L==2 .OR. L==3) THEN
                A=0.5D0
            ELSEIF (L==4) THEN
                A=1.D0
            END IF

            DO J=1,NV
                IF (J==1) THEN
                    VS(J)=V(J)+A*H
                ELSE
                    VS(J)=V(J)+A*K(L-1,J-1)
                END IF
            END DO

            CALL FUNCT(OM2,NV,VS,NKS,KS,F,FT)
            K(L,:)=H*F(:)

        END DO

!       CALCULATE NEW V

        DO J=1,NV
            IF (J==1) THEN
                V(J)=V(J)+H
            ELSE
                V(J)=V(J)+(K(1,J-1)+2*K(2,J-1)+2*K(3,J-1)+K(4,J-1))/6
            END IF
        END DO

    END DO

!   OUTPUT

    CALL FUNCT(OM2,NV,V,NKS,KS,F,FT)
    DO J=1,NV
        VOU_(J)=V(J)
    END DO
    VOU_(NV+1)=FT(3)
    VOU_(NV+2)=FT(4)

    DEALLOCATE(K,V,VS,F,FT,KS)

    RETURN
END SUBROUTINE

SUBROUTINE PROFIL(NH_,NV_,NVT_,VIN_,NKS_,KS_,PROF_)
    IMPLICIT NONE
    INTEGER,INTENT(IN)  :: NH_,NV_,NVT_,NKS_
    REAL*8,INTENT(IN)   :: VIN_(NV_+NVT_),KS_(NKS_)
    REAL*8,INTENT(OUT)  :: PROF_(NV_,0:NH_)
    REAL*8,ALLOCATABLE  :: K(:,:),V(:),VS(:),F(:),FT(:),KS(:),PROF(:,:)
    REAL*8              :: H,RB,A,OM2
    INTEGER             :: NV,NH,I,J,L,NKS

!   BANYAK KONSTANTA DAN VARIABEL
    NKS=NKS_
    NV=NV_

!   BANYAK STEP RADIUS
    NH=NH_

!   ALLOCATE
    ALLOCATE(K(0:4,NV-1),V(NV),VS(NV),F(NV-1),FT(4),KS(NKS),PROF(NV,0:NH))

    KS=KS_

!   VARIABEL TEBAKAN
    RB=VIN_(NV+1)
    OM2=VIN_(NV+2)

!   SYARAT AWAL
    DO J=1,NV
        V(J)=VIN_(J)
        PROF(J,0)=V(J)
    END DO

!   STEP
    H=(RB-V(1))/REAL(NH,8)

!   RUNGE-KUTTA

    K(0,:)=0.D0

    DO I=0,NH-1

!       CALCULATE K

        DO L=1,4

            IF (L==1) THEN
                A=0.D0
            ELSEIF (L==2 .OR. L==3) THEN
                A=0.5D0
            ELSEIF (L==4) THEN
                A=1.D0
            END IF

            DO J=1,NV
                IF (J==1) THEN
                    VS(J)=V(J)+A*H
                ELSE
                    VS(J)=V(J)+A*K(L-1,J-1)
                END IF
            END DO

            CALL FUNCT(OM2,NV,VS,NKS,KS,F,FT)
            K(L,:)=H*F(:)

        END DO

!       CALCULATE NEW V

        DO J=1,NV
            IF (J==1) THEN
                V(J)=V(J)+H
            ELSE
                V(J)=V(J)+(K(1,J-1)+2*K(2,J-1)+2*K(3,J-1)+K(4,J-1))/6
            END IF
            PROF(J,I+1)=V(J)
        END DO

    END DO

!   OUTPUT

    PROF_=PROF

    DEALLOCATE(K,V,VS,F,FT,KS,PROF)

    RETURN
END SUBROUTINE

!   FUNCTION

SUBROUTINE FUNCT(OM2_,NV_,V_,NKS_,KS_,F_,FT_)
    IMPLICIT NONE
    INTEGER,INTENT(IN)      :: NV_,NKS_
    REAL*8,INTENT(IN)       :: OM2_,V_(NV_),KS_(NKS_)
    REAL*8,INTENT(OUT)      :: F_(NV_-1),FT_(4)
    REAL*8,DIMENSION(NKS_)  :: KS
    REAL*8,EXTERNAL         :: RHO,DRHODP
    INTEGER                 :: NKS
    REAL*8                  :: PI,G,MS,RS,C,PR
    REAL*8                  :: R,P,M,N,NU,U,W,OM2
    REAL*8                  :: DPDR,DMDR,DNDR,DNUDR,DUDR,DWDR
    REAL*8                  :: LM,FP,FQ,FW,U0,W0,PN,DPN
    REAL*8		            :: RHOS,PS,DRHODPS

!   DUMMY VARIABLE

    R=V_(1)
    P=V_(2)
    M=V_(3)
    NU=V_(4)
    U=V_(5)
    W=V_(6)

    OM2=OM2_
    NKS=NKS_

!   KONSTANTA

    PI=2*ASIN(1.D0)
    G=1.323790281083862D-12
    MS=1.1154605324408694D15
    RS=1D3
    C=299792458.D0
    KS=KS_

!   PARAMETER BEBAS

    PR=KS(2)

!------------------------------------------------------
!   FUNGSI TOV
!------------------------------------------------------

    RHOS=RHO(P,NKS,KS)
    PS=P
    DRHODPS=DRHODP(P,NKS,KS)

!   DP/DR
    DPDR=-G*(PS+RHOS)/(R*R*RS) &
        *(M*MS+4*PI*R*R*R*RS*RS*RS*PS) &
        /(1-2*G*M*MS/(R*RS))
    F_(1)=DPDR

!   DM/DR
    DMDR=4*PI*RHOS*R*R*RS*RS*RS/MS
    F_(2)=DMDR

!   DNU/DR
    DNUDR=-DPDR/(PS+RHOS)
    F_(3)=DNUDR

!------------------------------------------------------
!   FUNGSI PULSATION
!------------------------------------------------------

!   LM
    LM=-LOG(1-2*M*MS*G/(R*RS))/2

!   FP
    FP=EXP(LM+3*NU)*(PS+RHOS)/(R*R*RS*RS*DRHODPS)

!   FQ
    FQ= - 4*EXP(LM+3*NU)*DPDR/(R*R*R*RS*RS*RS*RS) &
        - 8*PI*G*EXP(3*LM+3*NU)*PS*(PS+RHOS)/(R*R*RS*RS) &
        + EXP(LM+3*NU)*DPDR*DPDR/(R*R*RS*RS*RS*RS*(PS+RHOS))

!   FW
    FW=(EXP(3*LM+NU)*(PS+RHOS)/(R*R*RS*RS))

!   Du/DR
    DUDR=W*RS/FP
    F_(4)=DUDR

!   Dw/DR
    DWDR=-(FQ+OM2*1D6/(C*C)*FW)*U*RS
    F_(5)=DWDR

!------------------------------------------------------
!   SYARAT BATAS
!------------------------------------------------------

!   U(0)
    U0=R*R*R*RS*RS*RS*EXP(-NU)
    FT_(1)=U0

!   W(0)
    W0=3*EXP(LM+2*NU)*(PS+RHOS)/DRHODPS
    FT_(2)=W0

!   P(RB)
    PN=P
    FT_(3)=PN

!   DP(RB)
    DPN=-EXP(-(LM+2*NU))*W
    FT_(4)=DPN
!------------------------------------------------------

    RETURN
END SUBROUTINE

!   EQUATION OF STATE

REAL*8 FUNCTION RHO(P,NKS,KS) RESULT (Z)
    IMPLICIT NONE
    INTEGER,INTENT(IN)  :: NKS
    REAL*8,INTENT(IN)   :: P,KS(NKS)
    INTEGER             :: EOS

    EOS=INT(KS(1))

    IF (EOS==1) THEN

        IF (P .GT. 5.7303179771236057D-4) THEN
            Z = - 0.00539424227293517D0 - 14.074519182682236D0*P**0.4D0 &
               + 97.46083250026939D0*P**0.5D0 - 0.995470960266354D0*P**0.6D0 &
               + 1.0253381075812915D0*P - 1.1931311010943215D-6*P**2D0 &
               + 1.3376169363824982D-10*P**3D0
        ELSE
            Z = 0.00002017647113565056D0 - 3.0307140026467883D0*P**0.4D0 &
               + 37.86462985004705D0*P**0.5D0 + 87.20506994250873D0*P**0.6D0 &
               - 288.28438203725534D0*P + 173937.06289064788D0*P**2D0 &
               - 1.231803169235547D8*P**3D0
        END IF

    ELSEIF (EOS==2) THEN

        IF (P .GT. 20D0) THEN
            Z = 84.8948D0*P**0.50D0 + 0.962387D0*P - 0.00041175D0*P**2D0 + 1.78054D-7*P**3D0 &
               - 3.00051D-11*P**4 + 0.0561173D0*LOG(P)
        ELSE
            Z = 79.0511D0*P**0.5D0 + 4.01948D0*P - 0.250274D0*P**2D0 + 0.0134429D0*P**3D0 - 0.000274729D0*P**4D0
        END IF

    ELSEIF (EOS==3) THEN

        IF (P .GT. 20D0) THEN
            Z = 91.3156D0*P**0.5D0 - 0.178117D0*P - 0.0000718675D0*P**2D0 &
               + 1.1335599999999999D-7*P**3 - 2.14821D-11*P**4 - 0.0897087D0*LOG(P)
        ELSE
            Z = 78.712D0*P**0.5D0 + 3.86453D0*P - 0.261539D0*P**2D0 + 0.0132869D0*P**3D0 - 0.000255384D0*P**4D0
        END IF

    ELSEIF (EOS==4) THEN

        IF (P .GT. 20D0) THEN
            Z = 127.42D0*P**0.5D0 + 1.08439D0*P - 0.000131269D0*P**2D0 &
               + 2.4306000000000003D-8*P**3D0 - 1.76277D-12*P**4D0 + 0.0560273D0*LOG(P)
        ELSE
            Z = 107.974D0*P**0.5D0 + 10.6122D0*P - 0.82377D0*P**2D0 + 0.0468294D0*P**3D0 - 0.000997843D0*P**4D0
        END IF

    ELSEIF (EOS==5) THEN

        IF (P .GT. 20D0) THEN
            Z = 274.451D0*P**0.5D0 - 3.04169D0*P + 0.000722757D0*P**2D0 &
               - 1.0623599999999999D-7*P**3D0 + 6.53535D-12*P**4D0 + 1.29406D0*LOG(P)
        ELSE
            Z = 174.851D0*P**0.5D0 + 47.9142D0*P - 3.88717D0*P**2D0 + 0.204785D0*P**3D0 - 0.00417464D0*P**4D0
        END IF

    ELSEIF (EOS==6) THEN

        IF (P .GT. 20D0) THEN
            Z = 40.5554D0*P**0.5D0 - 0.0397487D0*P + 0.000554553D0*P**2D0 &
               - 1.5159899999999998D-7*P**3D0 - 2.81537D-11*P**4D0
        ELSE
            Z = 34.8868D0*P**0.5D0 + 2.84024D0*P - 0.213046D0*P**2D0 + 0.0109178D0*P**3D0 - 0.000215092D0*P**4D0
        END IF

    ELSEIF (EOS==7) THEN

        IF (P .GT. 20D0) THEN
            Z = 58.716D0*P**0.5D0 + 0.911915D0*P - 0.000032905700000000006D0*P**2D0 &
               + 7.871010000000001D-9*P**3D0 - 5.50353D-13*P**4D0
        ELSE
            Z = 44.2053D0*P**0.5D0 + 7.15356D0*P - 0.483251D0*P**2D0 + 0.0257778D0*P**3D0 - 0.000520182D0*P**4D0
        END IF

    END IF

    RETURN
END FUNCTION

REAL*8 FUNCTION DRHODP(P,NKS,KS) RESULT (Z)
    IMPLICIT NONE
    INTEGER,INTENT(IN)  :: NKS
    REAL*8,INTENT(IN)   :: P,KS(NKS)
    INTEGER             :: EOS

    EOS=INT(KS(1))

    IF (EOS==1) THEN

        IF (P .GT. 5.7303179771236057D-4) THEN
            Z = 1.0253381075812915D0 - 5.629807673072895D0/P**0.6D0 &
               + 48.730416250134695D0/P**0.5 - 0.5972825761598124/P**0.4D0 &
               - 2.386262202188643D-6*P + 4.0128508091474944D-10*P**2D0
        ELSE
            Z = - 288.28438203725534D0 - 1.2122856010587153D0/P**0.6D0 &
               + 18.932314925023526D0/P**0.5D0 + 52.32304196550523D0/P**0.4D0 &
               + 347874.12578129576D0*P - 3.695409507706641D8*P**2D0
        END IF

    ELSEIF(EOS==2) THEN

        IF (P .GT. 20D0) THEN
            Z = 0.962387D0 + 0.0561173D0/P + 42.4474D0/P**0.5D0 - 0.0008235D0*P &
               + 5.341619999999999D-7*P**2D0 - 1.200204D-10*P**3D0
        ELSE
            Z = 4.01948D0 + 39.52555D0/P**0.5D0 - 0.500548D0*P + 0.0403287D0*P**2D0 - 0.001098916D0*P**3D0
        END IF

    ELSEIF (EOS==3) THEN

        IF (P .GT. 20D0) THEN
            Z = - 0.178117D0 - 0.0897087D0/P + 45.6578D0/P**0.5D0 - 0.000143735D0*P &
               + 3.4006799999999995D-7*P**2D0 - 8.59284D-11*P**3D0
        ELSE
            Z = 3.86453D0 + 39.356D0/P**0.5D0 - 0.523078D0*P + 0.0398607D0*P**2D0 - 0.001021536D0*P**3D0
        END IF

    ELSEIF (EOS==4) THEN

        IF (P .GT. 20D0) THEN
            Z = 1.08439D0 + 0.0560273D0/P + 63.71D0/P**0.5D0 - 0.000262538D0*P &
               + 7.2918D-8*P**2D0 - 7.05108D-12*P**3D0
        ELSE
            Z = 10.6122D0 + 53.987D0/P**0.5D0 - 1.64754D0*P + 0.1404882D0*P**2D0 - 0.003991372D0*P**3D0
        END IF

    ELSEIF (EOS==5) THEN

        IF (P .GT. 20D0) THEN
            Z = -3.04169D0 + 1.29406D0/P + 137.2255D0/P**0.5D0 + 0.001445514D0*P &
               - 3.1870799999999997D-7*P**2D0 + 2.61414D-11*P**3D0
        ELSE
            Z = 47.9142D0 + 87.4255D0/P**0.5D0 - 7.77434D0*P + 0.614355D0*P**2D0 - 0.01669856D0*P**3D0
        END IF

    ELSEIF (EOS==6) THEN

        IF (P .GT. 20D0) THEN
            Z = -0.0397487D0 + 20.2777D0/P**0.5D0 + 0.001109106D0*P &
               - 4.5479699999999994D-7*P**2D0 - 1.126148D-10*P**3D0
        ELSE
            Z = 2.84024D0 + 17.4434D0/P**0.5D0 - 0.426092D0*P + 0.0327534D0*P**2D0 - 0.000860368D0*P**3D0
        END IF

    ELSEIF (EOS==7) THEN

        IF (P .GT. 20D0) THEN
            Z = 0.911915D0 + 29.358D0/P**0.5D0 - 0.00006581140000000001D0*P &
               + 2.3613030000000004D-8*P**2D0 - 2.201412D-12*P**3D0
        ELSE
            Z = 7.15356D0 + 22.10265D0/P**0.5D0 - 0.966502D0*P + 0.0773334D0*P**2D0 - 0.002080728D0*P**3D0
        END IF

    END IF

END FUNCTION
