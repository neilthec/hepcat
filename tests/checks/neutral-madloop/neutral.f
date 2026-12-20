C     Keep the native MadLoop spin sum, color sum and real projection.
      PROGRAM VPROBE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(3), P(0:3,3), E, C
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS, H, HELC(3,12)
      COMMON/@PREFIX@HELCONFIGS/HELC
      READ(*,*) C
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(2:3).NE.ZERO)) STOP 1
      E=PMASS(1)/2D0
      P(:,1)=(/PMASS(1),ZERO,ZERO,ZERO/)
      P(:,2)=(/E,E*DSQRT(1D0-C**2),ZERO,E*C/)
      P(:,3)=(/E,-P(1:3,2)/)
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,10ES28.17E3,I6)') 'VCHECK',PMASS(1),
     $     MDL_MZ,MDL_MW,MDL_MH,MDL_MT,MU_R,ANS(0:3,0),STATUS
C     The fixed helicity interface restores the factor of three
C     from averaging the initial spin in the unpolarized call.
      DO H=1,12
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $       ACC,STATUS)
        WRITE(*,'(A,3I4,4ES28.17E3,I6)') 'VHEL',HELC(:,H),
     $       ANS(0:3,0),STATUS
      ENDDO
      END
