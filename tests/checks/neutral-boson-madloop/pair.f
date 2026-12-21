C     Unequal masses and an explicit scattering angle on both sides.
      PROGRAM NEUTRAL_PROBE
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE '../../Source/vector.inc'
      INCLUDE 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE '../../Source/MODEL/input.inc'
      INTEGER STATUS,H,NHEL
      REAL*8 P(0:3,NEXTERNAL),ANS(0:3,0:1),ACC(0:1)
      REAL*8 PMASS(4),E,C,ZERO,PF,MUFACTOR,E3,E4,E1,E2,PI0
      PARAMETER (ZERO=0D0)
      COMPLEX*16 JAMPL(3,1,1)
      COMMON/ML5_0_0_1_JAMPL/JAMPL
      READ(*,*) NHEL,E,C,MUFACTOR
      CALL SETPARA('param_card.dat')
      MU_R=MUFACTOR*MDL_MZ
      CALL UPDATE_AS_PARAM(1)
      INCLUDE 'pmass.inc'
      IF (E.LE.PMASS(1)+PMASS(2)) STOP 1
      IF (E.LE.PMASS(3)+PMASS(4)) STOP 2
      E3=(E**2+PMASS(3)**2-PMASS(4)**2)/(2*E)
      E4=E-E3
      PF=DSQRT((E3-PMASS(3))*(E3+PMASS(3)))
      E1=(E**2+PMASS(1)**2-PMASS(2)**2)/(2*E)
      E2=E-E1
      PI0=DSQRT((E1-PMASS(1))*(E1+PMASS(1)))
      P(:,1)=(/E1,ZERO,ZERO,PI0/)
      P(:,2)=(/E2,ZERO,ZERO,-PI0/)
      P(:,3)=(/E3,PF*DSQRT(1D0-C**2),ZERO,PF*C/)
      P(:,4)=(/E4,-P(1:3,3)/)
      WRITE(*,'(A,11ES28.17E3)') 'INPUT',PMASS,
     $     MDL_MZ,MDL_MW,MDL_MH,MDL_MT,MU_R,AEWM1,AS
      CALL ML5_0_0_1_SLOOPMATRIXHEL_THRES(P,1,ANS,-1D0,
     $     ACC,STATUS)
      CALL olo_onshell(1D-10)
      DO H=-1,NHEL
        IF (H.EQ.0) CYCLE
        CALL ML5_0_0_1_SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $       ACC,STATUS)
        WRITE(*,'(A,I4,10ES28.17E3,I6)') 'ANSWER',H,ANS(0:3,0),
     $       JAMPL(:,1,1),STATUS
      ENDDO
      END
