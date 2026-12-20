C     External tree weights with all initial spins and colors averaged.
      PROGRAM CROSSED
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), ECM, E, K, COSINE, BORN
      PARAMETER (ZERO=0D0)
      READ(*,*) ECM,COSINE
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (PMASS(3).LE.ZERO.OR.PMASS(3).GE.ECM) STOP 1
      IF (ANY(PMASS(1:2).NE.ZERO).OR.PMASS(4).NE.ZERO) STOP 2
      E=ECM/2D0
      K=(ECM-PMASS(3))*(ECM+PMASS(3))/(2D0*ECM)
      P(:,1)=(/E,ZERO,ZERO,E/)
      P(:,2)=(/E,ZERO,ZERO,-E/)
      P(:,4)=(/K,K*DSQRT(1D0-COSINE**2),ZERO,K*COSINE/)
      P(:,3)=P(:,1)+P(:,2)-P(:,4)
      CALL SMATRIX(P,BORN)
      WRITE(*,'(A,6ES28.17E3)') 'CROSS',ECM,PMASS(3),MDL_MW,
     $     G*G/(16D0*ATAN(1D0)),COSINE,BORN
      END
