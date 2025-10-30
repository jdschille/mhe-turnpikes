classdef RTS
    methods(Static)
        
        function  [x,P] = predict(x,P,u,cost,p)
            A = full(p.Afun(x,u));
            Q = inv(cost.Q);

            P = A*P*A'+Q;
            x = p.f(x,u,zeros(p.q,1));
        end
        
        function [x,P] = filter(x,P,y,cost,p)
            C = p.C;
            R = inv(cost.R);
            
            K = (P*C')/(C*P*C'+R);
            P = (eye(p.n)-K*C)*P;
            x = x + K*(y-C*x);
        end
        
        function [xbk,Pbk] = smooth(xbk,Pbk,xf_j,Pf_j,xf_pred_jp1,Pf_pred_jp1,u_j,p)

            A = full(p.Afun(xf_j,u_j));

            G = (Pf_j*A'/Pf_pred_jp1);
            xbk = xf_j + G*(xbk-xf_pred_jp1);
            Pbk = Pf_j + G*(Pbk-Pf_pred_jp1)*G';
        end

    end
end