      PROGRAM CONTINUED
@DECLARATIONS@
      INTEGER AX0,AX1,AX2,REFLECT
      REAL*16 E0,V0
      COMPLEX*32 K0,TOTAL(3),BORN,LOCAL,FROOT,GROOT
      LOGICAL UPDATELOOP
      COMMON /TO_UPDATELOOP/UPDATELOOP
      UPDATELOOP=.TRUE.
      CALL SETPARA('param_card.dat')
      CALL MP_UPDATE_AS_PARAM()
      WRITE(*,'(A,13ES31.19E3)') 'INPUT',MDL_MH,MDL_MW,MDL_MZ,REAL(MU_R,16),
     $ MDL_ME,MDL_MM,MDL_MTA,MDL_MU,MDL_MD,MDL_MC,MDL_MS,MDL_MT,MDL_MB
      OPEN(10,FILE='../MadLoop5_resources/ML5_0_ColorNumFactors.dat')
      READ(10,*) CF_N
      CLOSE(10)
      OPEN(10,FILE='../MadLoop5_resources/ML5_0_ColorDenomFactors.dat')
      READ(10,*) CF_D
      CLOSE(10)
      IF (ANY(CF_D.NE.1)) ERROR STOP 'COLOR'
      COMPUTE_INTEGRAND_IN_QP=.TRUE.
      CHECKPHASE=.TRUE.
      HELDOUBLECHECKED=.FALSE.
      HELPICKED=1
      H=1
      FILTER_SO=.FALSE.
      NHEL=0
      MP_P=0
      E0=@PARENT@/2
      V0=@MASS@
      DO REFLECT=1,-1,-2
      DO AX0=0,@SPIN@
      DO AX1=0,@END@
      DO AX2=0,@END@
      WL=ZERO
      PL=ZERO
      DO I=1,MAXLWFSIZE
        WL(I,0,I,0)=1
      ENDDO
      WL(1,0,2,-1)=-1
      WL(2,0,1,-1)=1
      WL(3,0,4,-1)=1
      WL(4,0,3,-1)=-1
      LOOPCOEFS=ZERO
      AMPL=ZERO
      W=ZERO
      K0=REFLECT*IMAG1*SQRT(V0**2-E0**2)
      W(1,1)=-2*E0
      IF (@SPIN@.EQ.0) THEN
        W(5,1)=1
      ELSE
        W(6+MOD(AX0+2,3),1)=1
      ENDIF
      W(1,2:3)=E0
      W(4,2)=K0
      W(4,3)=-K0
      FROOT=SQRT(E0+K0)
      GROOT=V0/FROOT
      DO I=2,3
        J=MERGE(AX1,AX2,I.EQ.2)
        IF (@SCALAR@.EQ.1) THEN
          W(5,I)=1
        ELSEIF (@TOP@.EQ.1) THEN
          W(6-J,I)=MERGE(GROOT,FROOT,J.EQ.0)
          W(8-J,I)=(5-2*I)*MERGE(FROOT,GROOT,J.EQ.0)
        ELSEIF (J.EQ.0) THEN
          W(5,I)=K0/V0
          W(8,I)=(5-2*I)*E0/V0
        ELSE
          W(5+J,I)=1
        ENDIF
      ENDDO
@LOCAL@
      BORN=AMP(1)
      LOCAL=SUM(AMPL(1,:)*CF_N(1:NCTAMPS,1))/@COLOR@
C     The generated numerator is linear in the conjugate tree weight.
C     Replace its common weight by 1/Nc to retain a signed amplitude.
      AMP(1)=1.0_16/@COLOR@
      MP_LOOP_REQ_SO_DONE=.FALSE.
      CALL ML5_0_MP_COEF_CONSTRUCTION_1(MP_P,NHEL,H,IC)
@PROJECT@
      TOTAL=ZERO
@INTEGRALS@
      WRITE(*,'(A,4I4,10ES39.26E3)') 'RESULT',REFLECT,AX0,AX1,AX2,BORN,LOCAL,TOTAL
      ENDDO
      ENDDO
      ENDDO
      ENDDO
      END

@FUNCTIONS@
