C     Fixed-flavor MadLoop check. One complete set of four physical
C     momenta (E,px,py,pz in GeV) per record. Sum helicities exactly.
      PROGRAM VIRTUAL_SCAN
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      INTEGER STATUS
      REAL*8 P(0:3,4),ANS(0:3,0:1),PREC(0:1)
      CALL SETPARA('param_card.dat')
      MU_R = 1D0
      CALL UPDATE_AS_PARAM(1)
      OPEN(72,FILE='point.dat',STATUS='old')
      OPEN(73,FILE='ans.dat',STATUS='replace')
      DO
         READ(72,*,END=91) P
         CALL ML5_0_SLOOPMATRIXHEL_THRES(P,-1,ANS,-1D0,PREC,STATUS)
         WRITE(73,'(4ES28.17E3,I6)') ANS(0:3,0),STATUS
      ENDDO
 91   CLOSE(72)
      CLOSE(73)
      END
