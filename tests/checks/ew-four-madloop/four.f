C     Native spin sums average over 4 incoming spin combinations.
C     The helicity probe restores this factor when IDEN=4.
      PROGRAM FOURPROBE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), E, C, A
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS, H, HELC(4,@NCOMB@)
      COMMON/@PREFIX@HELCONFIGS/HELC
      READ(*,*) E,C,A
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS.NE.ZERO)) STOP 1
      E=E/2D0
      P(:,1)=(/E,ZERO,ZERO,E/)
      P(:,2)=(/E,ZERO,ZERO,-E/)
      P(:,3)=(/E,E*DSQRT(1D0-C**2)*DCOS(A),
     $           E*DSQRT(1D0-C**2)*DSIN(A),E*C/)
      P(:,4)=(/E,-P(1:3,3)/)
      CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,9ES28.17E3,I6)') 'VCHECK',MDL_MZ,
     $     MDL_MW,MDL_MH,MDL_MT,MU_R,ANS(0:3,0),STATUS
      DO H=1,@NCOMB@
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,
     $       ACC,STATUS)
        WRITE(*,'(A,4I4,4ES28.17E3,I6)') 'VHEL',HELC(:,H),
     $       ANS(0:3,0),STATUS
      ENDDO
      END
