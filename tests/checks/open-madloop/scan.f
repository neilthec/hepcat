C     Independent native MadLoop virtual interference. All energies
C     are physical, incoming momenta precede outgoing momenta.
      PROGRAM SCAN
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(@N@), P(0:3,@N@), E, Q, RATIO, ECM, C
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS
      READ(*,*) RATIO, ECM, C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      E=ECM/2D0
      IF (PMASS(1).EQ.ZERO) THEN
C        Positive beam axis along e+. C = cos(theta(e+,t)).
         P(:,1)=(/E,ZERO,ZERO,E/)
         P(:,2)=(/E,ZERO,ZERO,-E/)
      ELSE
         IF (PMASS(1).NE.ECM) STOP 1
         P(:,1)=(/ECM,ZERO,ZERO,ZERO/)
      ENDIF
      IF (PMASS(@N@-1).NE.PMASS(@N@)) STOP 2
      Q=DSQRT(E*E-PMASS(@N@)**2)
      P(:,@N@-1)=(/E,Q*DSQRT(1D0-C**2),ZERO,Q*C/)
      P(:,@N@)=(/E,-P(1:3,@N@-1)/)
      MU_R=RATIO*ECM
      CALL UPDATE_AS_PARAM()
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,7ES28.17E3,I6)') 'RESULT',PMASS(@N@),MU_R,
     $     G*G/(16D0*ATAN(1D0)),ANS(0:3,0),STATUS
      END
