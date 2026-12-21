C     One on-shell parent at rest, two outgoing particles.
      PROGRAM DECAY
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(3), P(0:3,3), C, R
      REAL*16 M,A,B,K,E1,E2,SH,CH
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS, H, HELC(3,@NHEL@)
      COMMON/@PREFIX@HELCONFIGS/HELC
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      M=PMASS(1)
      A=PMASS(2)
      B=PMASS(3)
      IF (M.LE.A+B) STOP 1
      K=SQRT((M**2-(A+B)**2)*(M**2-(A-B)**2))/(2*M)
      E1=SQRT(K*K+A*A)
      E2=SQRT(K*K+B*B)
      WRITE(*,'(A,7ES28.17E3)') 'INPUT', PMASS,
     $     MDL_MZ,MDL_MW,MDL_MH,MU_R
      DO
        READ(*,*,END=100) C
        R=DSQRT(1D0-C**2)
        P(:,1)=(/PMASS(1),ZERO,ZERO,ZERO/)
        P(:,2)=(/DBLE(E1),DBLE(K*R),ZERO,DBLE(K*C)/)
        P(:,3)=(/DBLE(E2),-P(1:3,2)/)
C       For a spin-1/2 parent avoid the two distinct HELAS
C       spin bases at exactly zero three-momentum. The boost
C       is collinear with the parent's fixed spin axis.
        IF (@BOOST@) THEN
          SH=1.e-15_16
          CH=SQRT(1+SH**2)
          P(0,1)=DBLE(CH*M)
          P(3,1)=DBLE(SH*M)
          P(0,2)=DBLE(CH*E1+SH*K*C)
          P(3,2)=DBLE(SH*E1+CH*K*C)
          P(0,3)=DBLE(CH*E2-SH*K*C)
          P(3,3)=DBLE(SH*E2-CH*K*C)
        ENDIF
C       The first call initializes CutTools before changing its
C       threshold below the square of every charged mass.
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,-1,ANS,-1D0,ACC,STATUS)
        CALL olo_onshell(1D-10)
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,-1,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,5ES28.17E3,I6)') 'ALL', C,ANS(0:3,0),STATUS
        DO H=1,@NHEL@
          CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $         ACC,STATUS)
          WRITE(*,'(A,3I4,4ES28.17E3,I6)') 'FIXED', HELC(:,H),
     $         ANS(0:3,0),STATUS
        ENDDO
      ENDDO
 100  CONTINUE
      END
