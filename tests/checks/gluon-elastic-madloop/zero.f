C   Pure loop square for the ten zero-Born spin choices.
      PROGRAM ZERO_BORN
      USE avh_olo_forCutTools, ONLY: olo_onshell
      IMPLICIT NONE
      INCLUDE 'coupl.inc'
      REAL*8 ZERO,P(0:3,4),PMASS(4),ENERGY,E,C
      PARAMETER (ZERO=0D0)
      REAL*8, ALLOCATABLE :: ANS(:,:),ACC(:)
      INTEGER STATUS,H,DIM,NSQ,HELC(4,16)
      COMMON/@PREFIX@HELCONFIGS/HELC
      CALL SETPARA('param_card.dat')
      INCLUDE 'pmass.inc'
      IF (SUM(PMASS).NE.ZERO) STOP 1
      CALL @PREFIX@GET_ANSWER_DIMENSION(DIM)
      CALL @PREFIX@GET_NSQSO_LOOP(NSQ)
      ALLOCATE(ANS(0:3,0:DIM),ACC(0:NSQ))
      WRITE(*,'(A,8ES28.17E3)') 'INPUT', MDL_MU,MDL_MD,MDL_MC,
     $     MDL_MS,MDL_MT,MDL_MB,MU_R,G
      DO
        READ(*,*,END=100) ENERGY,C
        E=ENERGY/2D0
        P(:,1)=(/E,ZERO,ZERO,E/)
        P(:,2)=(/E,ZERO,ZERO,-E/)
        P(:,3)=(/E,E*DSQRT(1D0-C**2),ZERO,E*C/)
        P(:,4)=(/E,-P(1:3,3)/)
        CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,1,ANS,-1D0,ACC,STATUS)
        CALL olo_onshell(1D-10)
        DO H=1,16
          IF (HELC(1,H)+HELC(2,H).EQ.HELC(3,H)+HELC(4,H)) CYCLE
          CALL @PREFIX@SLOOPMATRIXHEL_THRES(P,H,ANS,-1D0,ACC,STATUS)
          WRITE(*,'(A,2ES28.17E3,4I4,4ES28.17E3,I6)')
     $      'SQUARE', ENERGY,C,HELC(:,H),ANS(0:3,0),STATUS
        ENDDO
      ENDDO
 100  CONTINUE
      END
