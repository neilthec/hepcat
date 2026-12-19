C     One event per invocation, either VV > h or gg > boson pair.
C     MadLoop supplies the spin sum, each fixed helicity and the one
C     complex color-flow coefficient. No HEPCAT data enter here.
      PROGRAM LOOP_SCAN
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE '../../Source/vector.inc'
      INCLUDE 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'mp_coupl.inc'
      INTEGER STATUS,HEL,NHEL
      REAL*8 P(0:3,NEXTERNAL),ANS(0:3,0:1),PREC(0:1)
      COMPLEX*16 JAMPL(3,1,1)
      COMMON/ML5_0_0_1_JAMPL/JAMPL
      CALL SETPARA('param_card.dat')
      READ(*,*) NHEL,MDL_MH,MDL_MW,P
      MP__MDL_MW=MDL_MW
      MP__MDL_MH=MDL_MH
      CALL COUP()
C     Fixed scale gives a nonzero mixing log with argument exactly 1/4.
      MU_R=2D0*MDL_MW
      IF (NEXTERNAL.EQ.4) MU_R=P(0,1)+P(0,2)
      CALL UPDATE_AS_PARAM(1)
C     The first call initializes CutTools. Its OneLOop default cutoff
C     of 1e-6 GeV^2 would treat the electron mass squared as zero.
      CALL ML5_0_0_1_SLOOPMATRIXHEL_THRES(P,1,ANS,-1D0,PREC,STATUS)
      CALL olo_onshell(1D-10)
      DO HEL=-1,NHEL
        IF (HEL.EQ.0) CYCLE
        CALL ML5_0_0_1_SLOOPMATRIXHEL_THRES(P,HEL,ANS,-1D0,PREC,STATUS)
        WRITE(*,'(A,I4,6ES28.17E3,I6)') 'ANSWER',HEL,ANS(0:3,0),
     $       JAMPL(1,1,1),STATUS
      ENDDO
      END
