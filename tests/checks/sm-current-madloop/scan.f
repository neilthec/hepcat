C     Direct decay, no crossing. MadLoop averages over the three
C     initial spin states and sums over final helicities and colors.
      PROGRAM CURRENT
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(3), P(0:3,3), E, RATIO
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS
      READ(*,*) RATIO
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (PMASS(2)+PMASS(3).NE.ZERO) STOP 1
      E=PMASS(1)/2D0
      P(:,1)=(/2D0*E,ZERO,ZERO,ZERO/)
      P(:,2)=(/E,0.8D0*E,ZERO,0.6D0*E/)
      P(:,3)=(/E,-0.8D0*E,ZERO,-0.6D0*E/)
      MU_R=RATIO*PMASS(1)
      CALL UPDATE_AS_PARAM()
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,7ES28.17E3,I6)') 'RESULT',PMASS(1),MU_R,
     $     G*G/(16D0*ATAN(1D0)),ANS(0:3,0),STATUS
      END
