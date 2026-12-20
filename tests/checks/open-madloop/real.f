C     Massive three-body decay. F13 and F23 are twice the quark
C     and antiquark products with the gluon divided by ECM^2.
      PROGRAM REALDECAY
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), F13, F23, ECM, BORN
      REAL*8 E1, E3, P1Z, P1X2
      PARAMETER (ZERO=0D0)
      READ(*,*) F13,F23
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (PMASS(2).NE.PMASS(3).OR.PMASS(4).NE.ZERO) STOP 1
      ECM=PMASS(1)
      E1=ECM*(1D0-F23)/2D0
      E3=ECM*(F13+F23)/2D0
      P1Z=E1-(ECM**2*F13)/(2D0*E3)
      P1X2=E1**2-PMASS(2)**2-P1Z**2
      IF (P1X2.LE.ZERO) STOP 2
      P(:,1)=(/ECM,ZERO,ZERO,ZERO/)
      P(:,2)=(/E1,DSQRT(P1X2),ZERO,P1Z/)
      P(:,4)=(/E3,ZERO,ZERO,E3/)
      P(:,3)=P(:,1)-P(:,2)-P(:,4)
      CALL SMATRIX(P,BORN)
      WRITE(*,'(A,4ES28.17E3)') 'RESULT',PMASS(2),ECM,
     $     G*G/(16D0*ATAN(1D0)),BORN
      END
