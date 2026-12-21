C     Test the insertion in the time- or spacelike gluon exchange.
      PROGRAM QUARKVACUUM
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*8 PMASS(4),P(0:3,4),ECM,C,EI,EF,KI,KF,Q2
      INTEGER STATUS,I,N
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS.LE.0D0)) STOP 1
      READ(*,*) N
      DO I=1,N
        READ(*,*) ECM,C
        IF (ECM.LE.MAX(SUM(PMASS(:2)),SUM(PMASS(3:4)))) STOP 2
        EI=(ECM**2+PMASS(1)**2-PMASS(2)**2)/(2D0*ECM)
        EF=(ECM**2+PMASS(3)**2-PMASS(4)**2)/(2D0*ECM)
        KI=DSQRT((EI-PMASS(1))*(EI+PMASS(1)))
        KF=DSQRT((EF-PMASS(3))*(EF+PMASS(3)))
        P(:,1)=(/EI,0D0,0D0,KI/)
        P(:,2)=(/ECM-EI,0D0,0D0,-KI/)
        P(:,3)=(/EF,KF*DSQRT(1D0-C**2),0D0,KF*C/)
        P(:,4)=(/ECM-EF,-P(1:3,3)/)
        IF (@TIMELIKE@) THEN
          Q2=ECM**2
        ELSE
          Q2=(EI-EF)**2-SUM((P(1:3,1)-P(1:3,3))**2)
        ENDIF
        IF (I.EQ.1) THEN
          CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
          CALL olo_onshell(1D-9)
        ENDIF
        CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,I3,12ES28.17E3,I6)') 'VACUUM',I,PMASS,
     $       @MASS@,Q2,MU_R,G*G/(16D0*DATAN(1D0)),ANS(0:3,0),STATUS
      ENDDO
      END
