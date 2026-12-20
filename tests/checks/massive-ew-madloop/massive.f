C     Massive electroweak two-body decays. The first parent is at rest.
      PROGRAM MPROBE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE '../../Source/MODEL/input.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(3), P(0:3,3), E, C, Q
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS,H,HELC(3,@N@)
      COMMON/@PREFIX@HELCONFIGS/HELC
      READ(*,*) C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (PMASS(1).LE.PMASS(2)+PMASS(3)) STOP 1
      E=(PMASS(1)**2+PMASS(2)**2-PMASS(3)**2)/(2D0*PMASS(1))
      Q=DSQRT((E-PMASS(2))*(E+PMASS(2)))
      P(:,1)=(/PMASS(1),ZERO,ZERO,ZERO/)
      P(:,2)=(/E,Q*DSQRT(1D0-C**2),ZERO,Q*C/)
      P(:,3)=P(:,1)-P(:,2)
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,2ES28.17E3)') 'CTCHECK',AEWM1,
     $     DBLE(MDL_ECOUP_UV_EW_FIN_)
      WRITE(*,'(A,13ES28.17E3,I6)') 'VCHECK',PMASS,
     $     MDL_MZ,MDL_MW,MDL_MH,MDL_MT,MDL_MB,MU_R,ANS(0:3,0),
     $     STATUS
      DO H=1,@N@
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $       ACC,STATUS)
        WRITE(*,'(A,3I4,4ES28.17E3,I6)') 'VHEL',HELC(:,H),
     $       ANS(0:3,0),STATUS
      ENDDO
      END
