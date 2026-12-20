C     Parent at rest, gluon along +z. C is the cosine between the
C     b (or anti-b) and the gluon in the recoiling pair's rest frame.
      PROGRAM RADIATION
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), BORN
      REAL*8 ECM, FRACTION, C, EG, EQ, MQ, EB, Q, PZ, X, Y
      INTEGER IB, IH
      PARAMETER (ZERO=0D0, IB=@BOTTOM@, IH=5-IB)
      READ(*,*) FRACTION,C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      ECM=PMASS(1)
      IF (ECM.LE.PMASS(2)+PMASS(3).OR.PMASS(4).NE.ZERO) STOP 1
      EG=FRACTION*(ECM**2-(PMASS(2)+PMASS(3))**2)/(2D0*ECM)
      EQ=ECM-EG
      MQ=DSQRT(ECM**2-2D0*ECM*EG)
      EB=(MQ**2+PMASS(IB)**2-PMASS(IH)**2)/(2D0*MQ)
      Q=DSQRT((EB-PMASS(IB))*(EB+PMASS(IB)))
      PZ=Q*C
      P(:,1)=(/ECM,ZERO,ZERO,ZERO/)
      P(:,4)=(/EG,ZERO,ZERO,EG/)
      P(:,IB)=(/(EQ*EB-EG*PZ)/MQ,Q*DSQRT(1D0-C**2),ZERO,
     $            (EQ*PZ-EG*EB)/MQ/)
      P(:,IH)=P(:,1)-P(:,IB)-P(:,4)
      IF (DABS(P(0,IH)**2-SUM(P(1:3,IH)**2)-PMASS(IH)**2)
     $       .GT.1D-12*ECM**2) STOP 2
      X=2D0*EG*(P(0,IB)-P(3,IB))
      Y=2D0*EG*(P(0,IH)-P(3,IH))
C     Cross the top in top decay. Use the incoming mass shell but
C     the signed outgoing momentum in y = 2 p_t.k.
      IF (IB.EQ.2) Y=-2D0*ECM*EG
      CALL SMATRIX(P,BORN)
      WRITE(*,'(A,7ES28.17E3)') 'RESULT',PMASS(1:3),X,Y,
     $     G*G/(16D0*ATAN(1D0)),BORN
      END
