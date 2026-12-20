C     Independent closed fermion loop validation, all W polarizations.
      PROGRAM WWTEST
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*8 PMASS(4), P(0:3,4,999), E, C, KI, KF
      INTEGER STATUS, H, HELC(4,36), I
      COMMON/ML5_0_HELCONFIGS/HELC
      COMPLEX*16 TREE(4), B, SAVE77, TEMP(4)
      INTEGER IC(4), NSAMPLE, NSPIN
      IC=1
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.MDL_ME)) STOP 1
      IF (ANY(PMASS(3:4).NE.MDL_MW)) STOP 1
      READ(*,*) NSAMPLE,NSPIN
      IF (NSAMPLE.GT.999.OR.NSAMPLE.LT.1) STOP 2
      DO I=1,NSAMPLE
        READ(*,*) E,C
        E=E/2D0
        KI=DSQRT(E**2-PMASS(1)**2)
        KF=DSQRT(E**2-PMASS(3)**2)
        P(:,1,I)=(/E,0D0,0D0,KI/)
        P(:,2,I)=(/E,-P(1:3,1,I)/)
        P(:,3,I)=(/E,KF*DSQRT(1D0-C**2),0D0,KF*C/)
        P(:,4,I)=(/E,-P(1:3,3,I)/)
        IF (I.EQ.1) THEN
          CALL ML5_0_SLOOPMATRIX_THRES(P(:,:,I),ANS,-1D0,ACC,STATUS)
          CALL olo_onshell(1D-9)
        ENDIF
        CALL ML5_0_SLOOPMATRIX_THRES(P(:,:,I),ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,I3,5ES28.17E3,I6)') 'WAVERAGE',I,MU_R,ANS(0:3,0),STATUS
      ENDDO
C     Complete all spin averages before selecting helicities in MadLoop.
      DO I=1,NSPIN
        DO H=1,36
          CALL ML5_0_SLOOPMATRIXHEL_THRES(P(:,:,I),H,ANS,-1D0,ACC,STATUS)
          WRITE(*,'(A,I3,4I4,4ES28.17E3,I6)') 'WHELICITY',I,
     $           HELC(:,H),ANS(0:3,0),STATUS
        ENDDO
      ENDDO
C     Project each tree coefficient onto the coherent Born amplitude.
C     Split the Z contribution using its two independent couplings.
      DO I=1,NSAMPLE
        DO H=1,36
          CALL ML5_0_GET_AMP(P(:,:,I),HELC(:,H),IC,TREE)
          B=SUM(TREE)
          SAVE77=GC_77
          GC_77=(0D0,0D0)
          CALL ML5_0_GET_AMP(P(:,:,I),HELC(:,H),IC,TEMP)
          GC_77=SAVE77
          WRITE(*,'(A,I3,4I4,5ES28.17E3)') 'WTREE',I,HELC(:,H),
     $         DBLE(DCONJG(B)*TREE),DBLE(DCONJG(B)*TEMP(2))
        ENDDO
      ENDDO
      END
