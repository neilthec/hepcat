C     Fixed physical helicity, massless incoming g1 along +z.
      PROGRAM GG
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO, P(0:3,4), PMASS(4), ECM, E, C, ALPHAS
      REAL*8, ALLOCATABLE :: ANS(:,:), ACC(:)
      PARAMETER (ZERO=0D0)
      INTEGER STATUS, HEL, DIM, NSQ
      READ(*,*) ECM,C,ALPHAS,HEL
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (SUM(PMASS).NE.ZERO) STOP 1
      E=ECM/2D0
      P(:,1)=(/E,ZERO,ZERO,E/)
      P(:,2)=(/E,ZERO,ZERO,-E/)
      P(:,3)=(/E,E*DSQRT(1D0-C**2),ZERO,E*C/)
      P(:,4)=(/E,-P(1:3,3)/)
      CALL @PREFIX@GET_ANSWER_DIMENSION(DIM)
      CALL @PREFIX@GET_NSQSO_LOOP(NSQ)
      ALLOCATE(ANS(0:3,0:DIM),ACC(0:NSQ))
      CALL UPDATE_AS_PARAM2(ECM**2,ALPHAS)
      CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,HEL,ANS,-1D0,ACC,STATUS)
      WRITE(*,'(A,5ES28.17E3,I6)') 'RESULT',MU_R,
     $     G*G/(16D0*ATAN(1D0)),ANS(1:3,0),STATUS
      END
