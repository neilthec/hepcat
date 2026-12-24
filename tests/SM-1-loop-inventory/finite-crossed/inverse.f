C     Read the requested physical momenta in the generated MadLoop order.
C     Reuse the native survey's compiled model and reduction libraries.
      PROGRAM INVERSE_PROBE
      IMPLICIT NONE
      INCLUDE '../../Source/vector.inc'
      INCLUDE 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE '../../Source/MODEL/input.inc'
      INTEGER STATUS,J,N,I,K,H,NH,IDS(81)
      REAL*8 P(0:3,NEXTERNAL),ANS(0:3,0:1),ACC(0:1),SCALE0,STRONG
      CALL SETPARA('param_card.dat')
      READ(*,*) N,SCALE0,STRONG,NH
      IF(NH.LT.0.OR.NH.GT.81) STOP 1
      IF(NH.GT.0) READ(*,*) (IDS(K),K=1,NH)
      MU_R=SCALE0
C     MadEvent evolves the compiled input at 91.188 to the run scale.
C     This stand-alone call bypasses SETRUN. UPDATE_AS_PARAM uses G.
      G=DSQRT(4D0*DACOS(-1D0)*STRONG)
      CALL UPDATE_AS_PARAM(1)
      IF (DABS(G*G/(4D0*DACOS(-1D0))-STRONG).GT.1D-14) STOP 1
      IF (DABS(MU_R-SCALE0).GT.1D-12) STOP 1
      WRITE(*,'(A,2ES28.17E3)') 'MATCHED',G,MU_R
      DO I=1,N
        READ(*,*) ((P(J,K),J=0,3),K=1,NEXTERNAL)
        CALL ML5_0_0_1_SLOOPMATRIXHEL_THRES(P,-1,ANS,
     $       -1D0,ACC,STATUS)
        WRITE(*,'(A,I4,4ES28.17E3,I8)') 'ANSWER',I,ANS(0:3,0),STATUS
C       Fixed-helicity calls already restore HELAVGFACTOR. Sum only
C       physical beam helicities, leaving the scalar/color factors alone.
        DO H=1,NH
          CALL ML5_0_0_1_SLOOPMATRIXHEL_THRES(P,IDS(H),ANS,
     $            -1D0,ACC,STATUS)
          WRITE(*,'(A,2I4,4ES28.17E3,I8)') 'SELECT',I,IDS(H),
     $            ANS(0:3,0),STATUS
        ENDDO
      ENDDO
      END
