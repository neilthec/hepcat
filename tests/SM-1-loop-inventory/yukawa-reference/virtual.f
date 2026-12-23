C     External MadLoop check for a neutral boson pair and a massive quark.
      PROGRAM YUKAWA
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), ENERGY, C
      REAL*16 E, K, Q, A, B, F, R, EI
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      A=PMASS(1)
      B=PMASS(2)
      F=PMASS(3)
      WRITE(*,'(A,9ES28.17E3)') 'INPUT', PMASS,
     $     MDL_MZ,MDL_MW,MDL_MH,MU_R,G
      DO
        READ(*,*,END=100) ENERGY,C
        E=ENERGY
        IF (E.LE.MAX(A+B,2*F)) STOP 1
        EI=(E**2+A**2-B**2)/(2*E)
        K=SQRT((EI-A)*(EI+A))
        Q=SQRT((E/2-F)*(E/2+F))
        R=SQRT(1-REAL(C,16)**2)
        P(:,1)=(/DBLE(EI),ZERO,ZERO,DBLE(K)/)
        P(:,2)=(/DBLE(E-EI),ZERO,ZERO,-DBLE(K)/)
        P(:,3)=(/DBLE(E/2),DBLE(Q*R),ZERO,DBLE(Q*C)/)
        P(:,4)=(/DBLE(E/2),-P(1:3,3)/)
C       The first call initializes the scalar-integral library.
        CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        CALL olo_onshell(1D-10)
        CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,6ES28.17E3,I6)') 'RESULT',ENERGY,C,
     $         ANS(0:3,0),STATUS
      ENDDO
 100  CONTINUE
      END
