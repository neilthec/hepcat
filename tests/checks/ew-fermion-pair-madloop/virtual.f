C     Raw Feynman-gauge closed-fermion loops, no UV counterterms.
      PROGRAM CLOSED_PAIR
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*8 PMASS(4), P(0:3,4), E, C, KI, KF
      INTEGER STATUS
      LOGICAL WARM
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.MDL_ME)) STOP 1
      IF (ANY(PMASS(3:4).NE.MDL_MT)) STOP 1
      WARM=.TRUE.
      DO
        READ(*,*,END=99) E,C
        E=E/2D0
        KI=DSQRT(E**2-PMASS(1)**2)
        KF=DSQRT(E**2-PMASS(3)**2)
        P(:,1)=(/E,0D0,0D0,KI/)
        P(:,2)=(/E,-P(1:3,1)/)
        P(:,3)=(/E,KF*DSQRT(1D0-C**2),0D0,KF*C/)
        P(:,4)=(/E,-P(1:3,3)/)
        IF (WARM) THEN
          CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
          CALL olo_onshell(1D-9)
          WARM=.FALSE.
        ENDIF
        CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,5ES28.17E3,I6)') 'CLOSED',MU_R,ANS(0:3,0),STATUS
      ENDDO
 99   CONTINUE
      END
