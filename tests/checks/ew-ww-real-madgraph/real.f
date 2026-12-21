C     MadGraph's five-leg tree in physical order. The hard photon
C     travels along +z. In the W pair rest frame W- has positive px.
      PROGRAM REALPHOTON
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(5), P(0:3,5)
      REAL*8 E,R,C,Z,PHI,EG,EQ,MQ,EB,Q,PZ,SINT
      REAL*8 AVG,SPIN,WARD
      INTEGER H,IC(5),IDEN,NHEL(5,72)
      COMPLEX*16 AMP(28),JAMP(1)
      PARAMETER (ZERO=0D0)
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (PMASS(1).NE.PMASS(2).OR.PMASS(5).NE.ZERO) STOP 1
      IF (PMASS(3).NE.MDL_MW.OR.PMASS(4).NE.MDL_MW) STOP 1
      CALL GET_NHEL(IDEN,NHEL)
      IF (IDEN.NE.4) STOP 1
      IC=1
      DO
        READ(*,*,END=99) E,R,C,Z,PHI
        IF (E.LE.2D0*MDL_MW.OR.R.LE.ZERO.OR.R.GE.1D0) STOP 1
        IF (DABS(Z).GE.1D0.OR.DABS(C).GT.1D0) STOP 1
        EG=R*(E**2-4D0*MDL_MW**2)/(2D0*E)
        EQ=E-EG
        MQ=DSQRT(E**2-2D0*E*EG)
        EB=MQ/2D0
        Q=DSQRT((EB-MDL_MW)*(EB+MDL_MW))
        PZ=Q*C
        SINT=DSQRT(1D0-Z**2)
        P(:,1)=(/1D0,SINT*DCOS(PHI),SINT*DSIN(PHI),Z/)*(E/2D0)
        P(1:3,1)=P(1:3,1)*DSQRT(1D0-(2*PMASS(1)/E)**2)
        P(:,2)=(/E/2D0,-P(1:3,1)/)
        P(:,5)=(/EG,ZERO,ZERO,EG/)
        P(:,3)=(/(EQ*EB-EG*PZ)/MQ,Q*DSQRT(1D0-C**2),ZERO,
     $            (EQ*PZ-EG*EB)/MQ/)
        P(:,4)=(/E,ZERO,ZERO,ZERO/)-P(:,3)-P(:,5)
        IF (DABS(P(0,4)**2-SUM(P(1:3,4)**2)-MDL_MW**2)
     $       .GT.1D-12*E**2) STOP 2
        CALL SMATRIX(P,AVG)
        WRITE(*,'(A,ES28.17E3)') 'AVG',AVG
        DO H=1,72
          CALL GET_AMP(P,NHEL(1,H),IC,AMP)
          CALL GET_JAMP(AMP,JAMP)
          CALL GET_MATRIX(JAMP,SPIN)
          CALL WARD_AMP(P,NHEL(1,H),IC,AMP)
          CALL GET_JAMP(AMP,JAMP)
          CALL GET_MATRIX(JAMP,WARD)
          WRITE(*,'(A,5I4,2ES28.17E3)') 'SPIN',NHEL(1:2,H),
     $       2*NHEL(3:5,H),SPIN,WARD
        ENDDO
      ENDDO
 99   CONTINUE
      END
