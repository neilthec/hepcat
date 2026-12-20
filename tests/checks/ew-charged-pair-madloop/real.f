C     Real photon along +z. The top is in the x-z plane with positive
C     x in the pair rest frame. Beam one is the incoming electron.
      PROGRAM REALPHOTON
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(5), P(0:3,5), RESULT(0:3)
      REAL*8 E, R, C, Z, PHI, EG, EQ, MQ, EB, Q, PZ, SINT
      INTEGER H, IC(5), IDEN, NHEL(5,32)
      INTEGER NA
      PARAMETER (NA=@HALF@)
      COMPLEX*16 AMP(2*NA), PART(2*NA), JA(1), JB(1)
      REAL*8 MI, MF
      INTEGER CF(1), DENOM
      COMMON /COLOR_MATRIX/ CF,DENOM
      PARAMETER (ZERO=0D0)
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (PMASS(1).NE.PMASS(2).OR.PMASS(5).NE.ZERO) STOP 1
      IF (PMASS(3).NE.MDL_MT.OR.PMASS(4).NE.MDL_MT) STOP 1
      CALL GET_NHEL(IDEN,NHEL)
      IF (IDEN.NE.4) STOP 1
      IC=1
      DO
        READ(*,*,END=99) E,R,C,Z,PHI
        IF (E.LE.2D0*MDL_MT.OR.R.LE.ZERO.OR.R.GE.1D0) STOP 1
        IF (DABS(Z).GE.1D0.OR.DABS(C).GT.1D0) STOP 1
        EG=R*(E**2-4D0*MDL_MT**2)/(2D0*E)
        EQ=E-EG
        MQ=DSQRT(E**2-2D0*E*EG)
        EB=MQ/2D0
        Q=DSQRT((EB-MDL_MT)*(EB+MDL_MT))
        PZ=Q*C
        SINT=DSQRT(1D0-Z**2)
        P(:,1)=(/1D0,SINT*DCOS(PHI),SINT*DSIN(PHI),Z/)*(E/2D0)
        P(1:3,1)=P(1:3,1)*DSQRT(1D0-(2*PMASS(1)/E)**2)
        P(:,2)=(/E/2D0,-P(1:3,1)/)
        P(:,5)=(/EG,ZERO,ZERO,EG/)
        P(:,3)=(/(EQ*EB-EG*PZ)/MQ,Q*DSQRT(1D0-C**2),ZERO,
     $            (EQ*PZ-EG*EB)/MQ/)
        P(:,4)=(/E,ZERO,ZERO,ZERO/)-P(:,3)-P(:,5)
        IF (DABS(P(0,4)**2-SUM(P(1:3,4)**2)-MDL_MT**2)
     $       .GT.1D-12*E**2) STOP 2
C       Keep MadGraph's complete answer. Separately use its generated
C       helicity routines to resolve initial, final, and mixed terms.
        CALL SMATRIX(P,RESULT(0))
        RESULT(1:3)=ZERO
        DO H=1,32
          CALL GET_AMP(P,NHEL(1,H),IC,AMP)
          PART=AMP
          PART(1:NA)=ZERO
          CALL GET_JAMP(PART,JA)
          CALL GET_MATRIX(JA,MI)
          PART=AMP
          PART(NA+1:2*NA)=ZERO
          CALL GET_JAMP(PART,JB)
          CALL GET_MATRIX(JB,MF)
          RESULT(1)=RESULT(1)+MI
          RESULT(2)=RESULT(2)+MF
          RESULT(3)=RESULT(3)+2*CF(1)*DBLE(JA(1)*DCONJG(JB(1)))
     $                 /DENOM
        ENDDO
        RESULT(1:3)=RESULT(1:3)/IDEN
        WRITE(*,'(A,4ES28.17E3)') 'RPHOTON',RESULT
      ENDDO
 99   CONTINUE
      END
