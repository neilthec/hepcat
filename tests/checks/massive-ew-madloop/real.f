C     Parent at rest. c is the angle cosine between leg 2 and the
C     photon in the rest frame of the other two daughters.
      PROGRAM REALPHOTON
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), BORN
      REAL*8 M, R, C, EG, EQ, MQ, EB, Q, PZ, X, Y
      PARAMETER (ZERO=0D0)
      READ(*,*) R,C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      M=PMASS(1)
      IF (M.LE.PMASS(2)+PMASS(3).OR.PMASS(4).NE.ZERO) STOP 1
      EG=R*(M**2-(PMASS(2)+PMASS(3))**2)/(2D0*M)
      EQ=M-EG
      MQ=DSQRT(M**2-2D0*M*EG)
      EB=(MQ**2+PMASS(2)**2-PMASS(3)**2)/(2D0*MQ)
      Q=DSQRT((EB-PMASS(2))*(EB+PMASS(2)))
      PZ=Q*C
      P(:,1)=(/M,ZERO,ZERO,ZERO/)
      P(:,4)=(/EG,ZERO,ZERO,EG/)
      P(:,2)=(/(EQ*EB-EG*PZ)/MQ,Q*DSQRT(1D0-C**2),ZERO,
     $            (EQ*PZ-EG*EB)/MQ/)
      P(:,3)=P(:,1)-P(:,2)-P(:,4)
      IF (DABS(P(0,3)**2-SUM(P(1:3,3)**2)-PMASS(3)**2)
     $       .GT.1D-12*M**2) STOP 2
      X=2D0*EG*(P(0,2)-P(3,2))
      Y=2D0*EG*(P(0,3)-P(3,3))
      CALL SMATRIX(P,BORN)
      WRITE(*,'(A,6ES28.17E3)') 'RPHOTON',PMASS(1:3),X,Y,BORN
      END
