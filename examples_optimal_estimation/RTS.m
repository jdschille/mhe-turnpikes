classdef RTS
    methods(Static)
        
        function  [x,P] = predict(x,P,u,cost,p)
            A = p.A;
            B = p.B;
            Q = inv(cost.Q);

            P = A*P*A'+Q;
            x = A*x+B*u;
        end
        

        
        function [x,P] = filter(x,P,u,y,cost,p)
            C = p.C;
            D = p.D;
            R = inv(cost.R);
            
            K = (P*C')/(C*P*C'+R);
            P = (eye(size(p.A))-K*C)*P;
            x = x + K*(y-C*x-D*u);
        end
        
        function [xbk,Pbk] = smooth(xbk,Pbk,xf_j,Pf_j,xf_pred_jp1,Pf_pred_jp1,p)

            A = p.A;

            G = (Pf_j*A'/Pf_pred_jp1);
            xbk = xf_j + G*(xbk-xf_pred_jp1);
            Pbk = Pf_j + G*(Pbk-Pf_pred_jp1)*G';
        end

    end
end