C     Unchanged MadLoop virtual matrix element at a list of polar
C     angles. The driver returns the native spin average. The python
C     quadrature restores the physical neutrino spin normalization.
      PROGRAM RATESCAN
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), E, C
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS, H, N
      READ(*,*) N,E
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS.NE.ZERO)) STOP 1
      E=E/2D0
      P(:,1)=(/E,ZERO,ZERO,E/)
      P(:,2)=(/E,ZERO,ZERO,-E/)
      DO H=1,N
        READ(*,*) C
        P(:,3)=(/E,E*DSQRT(1D0-C**2),ZERO,E*C/)
        P(:,4)=(/E,-P(1:3,3)/)
        CALL @PREFIX@SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        WRITE(*,'(A,6ES28.17E3,I6)') 'ANGLE',C,MU_R,ANS(0:3,0),
     $       STATUS
      ENDDO
      END
