C     Unpolarized production of two equal-mass particles from a
C     massive initial pair. C is the angle cosine from leg 1 to 3.
      PROGRAM PHYSICALBORN
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), E, C, KI, KF, B
      PARAMETER (ZERO=0D0)
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (ANY(PMASS(:2).NE.MDL_ME)) STOP 1
      IF (ANY(PMASS(3:4).NE.MDL_MT)) STOP 1
      DO
        READ(*,*,END=99) E,C
        E=E/2D0
        KI=DSQRT(E**2-PMASS(1)**2)
        KF=DSQRT(E**2-PMASS(3)**2)
        P(:,1)=(/E,ZERO,ZERO,KI/)
        P(:,2)=(/E,ZERO,ZERO,-KI/)
        P(:,3)=(/E,KF*DSQRT(1D0-C**2),ZERO,KF*C/)
        P(:,4)=(/E,-P(1:3,3)/)
        CALL SMATRIX(P,B)
        WRITE(*,'(A,ES28.17E3)') 'RBORN',B
      ENDDO
 99   CONTINUE
      END
