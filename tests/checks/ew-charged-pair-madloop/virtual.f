C     Probe the physical-mass electroweak model. OneLOop measures its
C     absolute on-shell threshold against squared masses.
      PROGRAM PHYSICALVIRTUAL
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*8 ZERO, PMASS(4), P(0:3,4), E, C, KI, KF, THRESHOLD
      INTEGER STATUS
      LOGICAL WARM
      PARAMETER (ZERO=0D0)
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.MDL_ME)) STOP 1
      IF (ANY(PMASS(3:4).NE.MDL_MT)) STOP 1
      READ(*,*) THRESHOLD
      WARM=.TRUE.
      DO
        READ(*,*,END=99) E,C
        E=E/2D0
        KI=DSQRT(E**2-PMASS(1)**2)
        KF=DSQRT(E**2-PMASS(3)**2)
        P(:,1)=(/E,ZERO,ZERO,KI/)
        P(:,2)=(/E,ZERO,ZERO,-KI/)
        P(:,3)=(/E,KF*DSQRT(1D0-C**2),ZERO,KF*C/)
        P(:,4)=(/E,-P(1:3,3)/)
C       Discard the first call. CutTools initializes OneLOop there.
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
