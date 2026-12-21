C     Native MadLoop spin sum followed by all fixed spins.
      PROGRAM DECAY_PROBE
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE '../../Source/vector.inc'
      INCLUDE 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE '../../Source/MODEL/input.inc'
      INTEGER STATUS,H,NHEL
      REAL*8 P(0:3,NEXTERNAL),ANS(0:3,0:1),ACC(0:1)
      REAL*8 PMASS(3),E,C,ZERO,MUFACTOR
      PARAMETER (ZERO=0D0)
      COMPLEX*16 JAMPL(3,1,1)
      COMMON/@PREFIX@JAMPL/JAMPL
      READ(*,*) NHEL,C,MUFACTOR
      CALL SETPARA('param_card.dat')
      MU_R=MUFACTOR*MDL_MZ
      CALL UPDATE_AS_PARAM(1)
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(2:3).NE.ZERO)) STOP 1
      E=PMASS(1)/2D0
      P(:,1)=(/PMASS(1),ZERO,ZERO,ZERO/)
      P(:,2)=(/E,E*DSQRT(1D0-C**2),ZERO,E*C/)
      P(:,3)=(/E,-P(1:3,2)/)
      WRITE(*,'(A,8ES28.17E3)') 'INPUT',PMASS(1),
     $     MDL_MZ,MDL_MW,MDL_MH,MDL_MT,MU_R,AEWM1,AS
C     The first call initializes CutTools. Set the threshold
C     below the square of the smallest charged fermion mass.
      CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,1,ANS,-1D0,
     $     ACC,STATUS)
      CALL olo_onshell(1D-10)
      DO H=-1,NHEL
        IF (H.EQ.0) CYCLE
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $       ACC,STATUS)
        WRITE(*,'(A,I4,10ES28.17E3,I6)') 'ANSWER',H,ANS(0:3,0),
     $       JAMPL(:,1,1),STATUS
      ENDDO
      END
