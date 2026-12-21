C   Full order-separated four-quark interference.
      PROGRAM PAIRS
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), ENERGY, C
      REAL*16 E, K, Q, A, B, R, F, G4, EI, EF
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      REAL*16 IMAGES(3,NSQUAREDSO)
      COMMON/READ_PHASE/IMAGES
      INTEGER STATUS, H, HELC(4,16)
      COMMON/@PREFIX@HELCONFIGS/HELC
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      A=PMASS(1)
      B=PMASS(2)
      F=PMASS(3)
      G4=PMASS(4)
      WRITE(*,'(A,9ES28.17E3)') 'INPUT', PMASS,
     $     MDL_MZ,MDL_MW,MDL_MH,MU_R,G
      DO
        READ(*,*,END=100) ENERGY,C
        E=ENERGY
        IF (E.LE.MAX(A+B,F+G4)) STOP 1
        EI=(E**2+A**2-B**2)/(2*E)
        EF=(E**2+F**2-G4**2)/(2*E)
        K=SQRT((EI-A)*(EI+A))
        Q=SQRT((EF-F)*(EF+F))
        R=SQRT(1-REAL(C,16)**2)
        P(:,1)=(/DBLE(EI),ZERO,ZERO,DBLE(K)/)
        P(:,2)=(/DBLE(E-EI),ZERO,ZERO,-DBLE(K)/)
        P(:,3)=(/DBLE(EF),DBLE(Q*R),ZERO,DBLE(Q*C)/)
        P(:,4)=(/DBLE(E-EF),-P(1:3,3)/)
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,1,ANS,-1D0,ACC,STATUS)
        CALL olo_onshell(1D-10)
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,-1,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,*(ES28.17E3))',ADVANCE='NO')
     $      'ALL',ENERGY,C,ANS(0:3,0),
     $      ANS(0,NSQSO_BORN:1:-1),ANS(1:3,NSQUAREDSO:1:-1)
        WRITE(*,'(I6)') STATUS
        WRITE(*,'(A,12ES28.17E3)') 'PHASE',
     $      IMAGES(:,NSQUAREDSO:1:-1)/36.0E0_16
        DO H=1,16
          CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $         ACC,STATUS)
          WRITE(*,'(A,4I4,*(ES28.17E3))',ADVANCE='NO')
     $         'FIXED', HELC(:,H),
     $         ANS(0:3,0),
     $      ANS(0,NSQSO_BORN:1:-1),ANS(1:3,NSQUAREDSO:1:-1)
          WRITE(*,'(I6)') STATUS
          WRITE(*,'(A,12ES28.17E3)') 'PHASE',
     $      IMAGES(:,NSQUAREDSO:1:-1)/9.0E0_16
        ENDDO
      ENDDO
 100  CONTINUE
      END
