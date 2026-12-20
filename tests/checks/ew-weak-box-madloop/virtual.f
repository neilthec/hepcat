C     Four-link weak products in Feynman gauge with all widths zero.
      PROGRAM WEAK_BOX
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*8 PMASS(4), P(0:3,4), E, C, KI, KF
      INTEGER STATUS, H, HELC(4,16)
      COMMON/ML5_0_HELCONFIGS/HELC
      LOGICAL WARM, FOUND
      REAL*8 SAMPLE(0:3,4), ES, CS
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.MDL_ME)) STOP 1
      IF (ANY(PMASS(3:4).NE.MDL_@MASS@)) STOP 1
      READ(*,*) ES,CS
      WARM=.TRUE.
      FOUND=.FALSE.
      DO
        READ(*,*,END=99) E,C
        E=E/2D0
        KI=DSQRT(E**2-PMASS(1)**2)
        KF=DSQRT(E**2-PMASS(3)**2)
        P(:,1)=(/E,0D0,0D0,KI/)
        P(:,2)=(/E,-P(1:3,1)/)
        P(:,3)=(/E,KF*DSQRT(1D0-C**2),0D0,KF*C/)
        P(:,4)=(/E,-P(1:3,3)/)
        IF (WARM) THEN
          CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
          CALL olo_onshell(1D-9)
          WARM=.FALSE.
        ENDIF
        CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,5ES28.17E3,I6)') 'WEAKBOX',MU_R,ANS(0:3,0),STATUS
        IF (E.EQ.ES/2D0.AND.C.EQ.CS) THEN
          SAMPLE=P
          FOUND=.TRUE.
        ENDIF
      ENDDO
C     The selected helicity persists in MadLoop. Only request it once
C     all native spin averages have been returned.
 99   IF (.NOT.FOUND) STOP 2
      DO H=1,16
        CALL ML5_0_SLOOPMATRIXHEL_THRES(SAMPLE,H,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,4I4,4ES28.17E3,I6)') 'WHELICITY',HELC(:,H),
     $       ANS(0:3,0),STATUS
      ENDDO
      END
