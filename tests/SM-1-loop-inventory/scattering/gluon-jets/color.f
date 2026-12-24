              by=0
              dy=0
              call open_line
c             Project the three-gluon exchange on [Ta,Tb].
c             As in polarization(), the y component denotes i*y.
              metric=-pol(1,0)*pol(1,1)+pol(2,0)*pol(2,1)
     &               -pol(3,0)*pol(3,1)
              current=metric*(kin(:,0)-kin(:,1))
     &         -2*sum(pol(1:3,0)*kin(1:3,1))*pol(:,1)
     &         +2*sum(pol(1:3,1)*kin(1:3,0))*pol(:,0)
              do i=0,1
                sg=1-2*i
                ea(1,1)=current(0)+sg*current(3)
                ea(2,2)=current(0)-sg*current(3)
                ea(1,2)=sg*(current(1)+current(2))
                ea(2,1)=sg*(current(1)-current(2))
                comm=-gs**2*dot_product(x(:,i),matmul(ea,y(:,i)))/s
                cc=comm*(2*gl+res(:,i))
                cc(1)=cc(1)+ggmass*comm/s
                by(0)=by(0)+comm
                by(1)=by(1)-comm
                dy(:,0)=dy(:,0)+cc
                dy(:,1)=dy(:,1)-cc
              enddo
              do i=0,1
                norm=(16*by(i)-2*by(1-i))/3
                tree=tree+norm*by(i)
                total=total+2*norm*dy(:,i)
              enddo
