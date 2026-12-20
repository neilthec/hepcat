C     Complex virtual amplitude for the one color and helicity of hh > hh.
C     hhhh.py checks the common block dimensions and the color projection.
      PROGRAM HPROBE
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      REAL*8 ZERO, PMASS(4), P(0:3,4), E, CT, ES, K, X, Z
      PARAMETER (ZERO=0D0)
      REAL*8 ANS(0:3,0:MAX(NSQSO_BORN,NSQUAREDSO))
      REAL*8 ACC(0:NSQUAREDSO)
      INTEGER STATUS
      COMPLEX*16 AB(4), AT(3,40)
      COMMON/ML5_0_AMPS/AB
      COMMON/ML5_0_AMPL/AT
      COMPLEX*16 RES(3,63)
      INTEGER SEEN(63)
      COMMON/HHHHLOG/RES,SEEN
      COMPLEX*16 B, V(3)
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      WRITE(*,'(A,2ES27.16E3)') 'MASS ',PMASS(1),MU_R
      DO
        READ(*,*,END=100) ES,CT
        E=ES/2D0
        K=SQRT(E*E-PMASS(1)**2)
        Z=K*CT
        X=K*SQRT(1D0-CT**2)
        P(:,1)=(/E,ZERO,ZERO,K/)
        P(:,2)=(/E,ZERO,ZERO,-K/)
        P(:,3)=(/E,X,ZERO,Z/)
        P(:,4)=(/E,-X,ZERO,-Z/)
        RES=(0D0,0D0)
        SEEN=0
        CALL ML5_0_SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)
        IF (ANY(SEEN.NE.1)) ERROR STOP 'Expected one reduction per group'
        B=SUM(AB)
        IF (ABS(B).LT.1D-8) ERROR STOP 'Singular Born projection'
C       Undo only the common complex Born conjugate. MadLoop has already
C       included the fermion colors and symmetry factors in each group.
C       All R2 and UV terms are unprojected and have unit color weight.
        V=SUM(RES,DIM=2)/CONJG(B)+SUM(AT,DIM=2)
        WRITE(*,'(A,I6,14ES27.16E3)') 'HH ',STATUS,ES,CT,ANS(0:3,0),B,V
      ENDDO
 100  CONTINUE
      END

C     Capture the three complex coefficients before MadLoop takes the
C     real part. No values returned by the reduction are changed.
      SUBROUTINE HHHHSAVE(ID,IN,NORM)
      IMPLICIT NONE
      INTEGER ID
      COMPLEX*16 IN(3),RES(3,63)
      INTEGER SEEN(63)
      COMMON/HHHHLOG/RES,SEEN
      REAL*8 NORM
      IF (ID.LT.1.OR.ID.GT.63) ERROR STOP 'Unexpected CutTools group'
      RES(:,ID)=NORM*IN
      SEEN(ID)=SEEN(ID)+1
      END
