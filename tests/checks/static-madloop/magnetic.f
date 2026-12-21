C   Elastic backward scattering at tau=K**2/M**2.
      PROGRAM PAIRS
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), ENERGY, C
      REAL*16 E, K, Q, A, B
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS, H, HELC(4,16)
      COMMON/@PREFIX@HELCONFIGS/HELC
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      A=PMASS(1)
      B=PMASS(2)
      WRITE(*,'(A,9ES28.17E3)') 'INPUT', PMASS,
     $     MDL_MZ,MDL_MW,MDL_MH,MU_R,G
      DO
        READ(*,*,END=100) C
        K=SQRT(REAL(C,16))*A
        E=SQRT(A*A+K*K)
        Q=SQRT(B*B+K*K)
        ENERGY=DBLE(E+Q)
        P(:,1)=(/DBLE(E),ZERO,ZERO,DBLE(K)/)
        P(:,2)=(/DBLE(Q),ZERO,ZERO,-DBLE(K)/)
        P(:,3)=(/DBLE(E),ZERO,ZERO,-DBLE(K)/)
        P(:,4)=(/DBLE(Q),ZERO,ZERO,DBLE(K)/)
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,-1,ANS,-1D0,ACC,STATUS)
        CALL olo_onshell(1D-10)
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,-1,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,6ES28.17E3,I6)') 'ALL',ENERGY,C,ANS(0:3,0),STATUS
        DO H=1,16
          CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $         ACC,STATUS)
          WRITE(*,'(A,4I4,4ES28.17E3,I6)') 'FIXED', HELC(:,H),
     $         ANS(0:3,0),STATUS
        ENDDO
      ENDDO
 100  CONTINUE
      END
