C     Z at rest. Outgoing labels 1,2,3 = u, ubar, g.
C     F12, F13 are the corresponding pair invariants in units of MZ^2.
      PROGRAM JET
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), RATIO, F12, F13
      REAL*8 E1, E2, C, ECM
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS
      READ(*,*) RATIO,F12,F13
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (SUM(PMASS(2:4)).NE.ZERO) STOP 1
      ECM=PMASS(1)
      E1=ECM*(F12+F13)/2D0
      E2=ECM*(1D0-F13)/2D0
      C=1D0-ECM**2*F12/(2D0*E1*E2)
      IF (DABS(C).GE.1D0) STOP 2
      P(:,1)=(/ECM,ZERO,ZERO,ZERO/)
      P(:,2)=(/E1,ZERO,ZERO,E1/)
      P(:,3)=(/E2,E2*DSQRT(1D0-C**2),ZERO,E2*C/)
      P(:,4)=P(:,1)-P(:,2)-P(:,3)
      MU_R=RATIO*ECM
      CALL UPDATE_AS_PARAM()
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,7ES28.17E3,I6)') 'RESULT',ECM,MU_R,
     $     G*G/(16D0*ATAN(1D0)),ANS(0:3,0),STATUS
      END
