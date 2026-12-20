C     Three massless daughters. The photon is leg four in MadGraph.
      PROGRAM RADIATIVE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), BORN, M, E1, EG, PT, PZ
      REAL*8 X, Y, S12, TOL, AXIS(3), TRANS(3), INVARIANT
      INTEGER I, ROTATE
      PARAMETER (ZERO=0D0)
      READ(*,*) X,Y,ROTATE
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(2:4).NE.ZERO)) STOP 1
      M=PMASS(1)
      S12=M*M-X-Y
      IF (MIN(X,Y,S12).LE.ZERO) STOP 2
      E1=(M*M-Y)/(2D0*M)
      EG=(X+Y)/(2D0*M)
      PZ=E1-X/(2D0*EG)
      PT=DSQRT(X*Y*S12)/(X+Y)
      AXIS=(/ZERO,ZERO,1D0/)
      TRANS=(/1D0,ZERO,ZERO/)
      IF (ROTATE.EQ.1) THEN
        AXIS=(/0.6D0,ZERO,0.8D0/)
        TRANS=(/ZERO,1D0,ZERO/)
      ENDIF
      P(:,1)=(/M,ZERO,ZERO,ZERO/)
      P(:,2)=(/E1,PT*TRANS+PZ*AXIS/)
      P(:,4)=(/EG,EG*AXIS/)
      P(:,3)=P(:,1)-P(:,2)-P(:,4)
      TOL=1D-13*M*M
      DO I=2,4
        IF (ABS(P(0,I)**2-SUM(P(1:3,I)**2)).GT.TOL) STOP 3
      ENDDO
      DO I=2,3
        INVARIANT=2D0*(EG*P(0,I)-SUM(P(1:3,I)*P(1:3,4)))
        IF (ABS(INVARIANT-MERGE(X,Y,I.EQ.2)).GT.TOL) STOP 4
      ENDDO
      CALL SMATRIX(P,BORN)
      WRITE(*,'(A,6ES28.17E3)') 'RADCHECK',M,MDL_MZ,MDL_MW,
     $     X,Y,BORN
      END
