c         Interchange both outgoing spinors and the exchanged momentum.
c         Form the antisymmetric sum before squaring and interfering.
          direct=born
          variation=v
          transfer=t
          r=real(p(:,1),16)-real(p(:,4),16)
          t=r(0)**2-sum(r(1:3)**2)
          call exchange(merge(d,a,sa.gt.0),merge(a,d,sa.gt.0),
     &                  merge(c,b,sb.gt.0),merge(b,c,sb.gt.0))
          t=transfer
          born=direct-born
          v=variation-v
