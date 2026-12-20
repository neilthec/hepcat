C     Direct 1 -> 2 with unequal masses. Incoming particle at rest.
      PROGRAM DECAY
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(3), P(0:3,3), ECM, E2, Q, C, RATIO
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS
      PARAMETER (ZERO=0D0)
      READ(*,*) RATIO, C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      ECM=PMASS(1)
      IF (ECM.LE.PMASS(2)+PMASS(3)) STOP 1
      E2=(ECM**2+PMASS(2)**2-PMASS(3)**2)/(2D0*ECM)
      Q=DSQRT((E2-PMASS(2))*(E2+PMASS(2)))
      P(:,1)=(/ECM,ZERO,ZERO,ZERO/)
      P(:,2)=(/E2,Q*DSQRT(1D0-C**2),ZERO,Q*C/)
      P(:,3)=P(:,1)-P(:,2)
      MU_R=RATIO*ECM
      CALL UPDATE_AS_PARAM()
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,9ES28.17E3,I6)') 'RESULT',PMASS,MU_R,
     $     G*G/(16D0*ATAN(1D0)),ANS(0:3,0),STATUS
      END
