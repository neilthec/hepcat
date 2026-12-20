C     The invariant pair carries momentum opposite to the photon.
C     Average over the six signed Cartesian axes of the incoming beam.
      PROGRAM REALPHOTON
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(5), P(0:3,5), BORN(6)
      REAL*8 E, R, C, EG, EQ, MQ, EB, Q, PZ, X, Y
      INTEGER I, H, T
      PARAMETER (ZERO=0D0)
      READ(*,*) E,R,C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.ZERO).OR.PMASS(5).NE.ZERO) STOP 1
      IF (PMASS(3).NE.MDL_MT.OR.PMASS(4).NE.MDL_MT) STOP 1
      IF (E.LE.2D0*MDL_MT) STOP 1
      EG=R*(E**2-4D0*MDL_MT**2)/(2D0*E)
      EQ=E-EG
      MQ=DSQRT(E**2-2D0*E*EG)
      EB=MQ/2D0
      Q=DSQRT((EB-MDL_MT)*(EB+MDL_MT))
      PZ=Q*C
      P(:,5)=(/EG,ZERO,ZERO,EG/)
      P(:,3)=(/(EQ*EB-EG*PZ)/MQ,Q*DSQRT(1D0-C**2),ZERO,
     $            (EQ*PZ-EG*EB)/MQ/)
      P(:,4)=(/E,ZERO,ZERO,ZERO/)-P(:,3)-P(:,5)
      IF (DABS(P(0,4)**2-SUM(P(1:3,4)**2)-MDL_MT**2)
     $       .GT.1D-12*E**2) STOP 2
      X=2D0*EG*(P(0,3)-P(3,3))
      Y=2D0*EG*(P(0,4)-P(3,4))
      T=0
      DO I=1,3
        DO H=1,-1,-2
          P(:,1)=(/E/2D0,ZERO,ZERO,ZERO/)
          P(I,1)=H*E/2D0
          P(:,2)=(/E/2D0,-P(1:3,1)/)
          T=T+1
          CALL SMATRIX(P,BORN(T))
        ENDDO
      ENDDO
      WRITE(*,'(A,8ES28.17E3)') 'RPHOTON',X,Y,BORN
      END
