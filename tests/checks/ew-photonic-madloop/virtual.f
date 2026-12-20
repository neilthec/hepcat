C     Standalone MadLoop probe. Beam one is the charged lepton.
      PROGRAM PHOTONIC
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*8 ZERO, PMASS(4), P(0:3,4), E, C, KI, KF, THRESHOLD
      INTEGER STATUS, STEP
      REAL*16 I2, XX, ZZ
      REAL*8 CZ, GRID
      LOGICAL WARM
      PARAMETER (ZERO=0D0)
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.MDL_ME)) STOP 1
      IF (ANY(PMASS(3:4).NE.MDL_MT)) STOP 1
      READ(*,*) THRESHOLD, STEP
      WARM=.TRUE.
      DO
        READ(*,*,END=99) E,C
        E=E/2D0
        KI=DSQRT(E**2-PMASS(1)**2)
        KF=DSQRT(E**2-PMASS(3)**2)
        IF (STEP.EQ.0) THEN
C         Usual axis-aligned beam, kept as a precision diagnostic.
          P(:,1)=(/E,ZERO,ZERO,KI/)
          P(:,3)=(/E,KF*DSQRT(1D0-C**2),ZERO,KF*C/)
        ELSE
C         Make both longitudinal momenta integer multiples of the
C         spacing at twice the beam energy. Their sums are exact.
C         Supply the remaining beam momentum in a transverse component
C         computed in quadruple precision before the double interface.
          GRID=SPACING(2D0*E)
          I2=REAL(E,16)**2-REAL(PMASS(1),16)**2
          ZZ=REAL(AINT(KI/GRID)*GRID,16)-STEP*REAL(GRID,16)
          XX=SQRT(I2-ZZ**2)
          CZ=ANINT(C*KF/GRID)*GRID
          P(:,1)=(/E,DBLE(XX),ZERO,DBLE(ZZ)/)
          P(:,3)=(/E,ZERO,DSQRT(KF**2-CZ**2),CZ/)
          IF (ABS(DBLE(ZZ)*CZ/(KI*KF)-C).GT.1D-14) STOP 2
          IF (ABS(REAL(E,16)**2-SUM(REAL(P(1:3,1),16)**2)
     $        -REAL(PMASS(1),16)**2).GT.1Q-20) STOP 2
        ENDIF
        P(:,2)=(/E,-P(1:3,1)/)
        P(:,4)=(/E,-P(1:3,3)/)
C       CutTools sets its default OneLOop threshold on first use.
C       That value exceeds the electron mass squared. Discard this call.
        IF (WARM) THEN
          CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
          CALL olo_onshell(THRESHOLD)
          WARM=.FALSE.
        ENDIF
        CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,5ES28.17E3,I6)') 'VIRTUAL',MU_R,
     $       ANS(0:3,0), STATUS
      ENDDO
 99   CONTINUE
      END
