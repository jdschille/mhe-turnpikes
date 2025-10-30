classdef NLP
    methods(Static)
        
        function solver = create(N,cost,p)
        % Create NLP to solve FIE/MHE problems

            import casadi.*

            %cost parameters
            Q = cost.Q;
            R = cost.R;
            G = cost.G;

            % Shooting structure
            X = SX.sym('X',p.n,N+1);
            W = SX.sym('W',p.n,N);

            % Parameter structure
            U = SX.sym('U',p.m,N+1);
            Y = SX.sym('Y',p.p,N+1);
            Xp = SX.sym('Xp',p.n,1);
            Pp = SX.sym('Pp',p.n,p.n);

            % Prior weighting
            obj = (X(:,1) - Xp)'*Pp*(X(:,1) - Xp);

            % Stage cost and equality constraints
            g = [];
            for i = 1:N
                Dw = W(:,i);
                Dy = Y(:,i) - p.h(X(:,i),U(:,i),zeros(p.p,1));    
                obj = obj + (Dw'*Q*Dw + Dy'*R*Dy);

                g = [g; X(:,i+1) - p.f(X(:,i), U(:,i), W(:,i))];
            end

            % terminal cost
            Dy = Y(:,N+1) - p.h(X(:,N+1),U(:,N+1),zeros(p.p,1));
            obj = obj + Dy'*G*Dy;

            % inequality constraints (for y-h(x,u) \in V)
            for i = 1:N+1
                g = [g; Y(:,i) - p.h(X(:,i),U(:,i),zeros(p.p,1))];
            end


            % Formulate NLP and solver
            opt_var = vertcat(reshape(X,numel(X),1),reshape(W,numel(W),1));
            opt_params = vertcat(reshape(U,numel(U),1),reshape(Y,numel(Y),1),...
                Xp,reshape(Pp,numel(Pp),1));
            nlp = struct('x',opt_var,'p',opt_params,'f',obj,'g',g);
            opts = struct;
            opts.ipopt.max_iter = 5e6; 
            opts.ipopt.print_level =0;
            opts.print_time = 0;
            solver = nlpsol('solver', 'ipopt', nlp, opts);
        end
        
        function warmstart = init(N,sol,input,p)
        % Create warmstart for NLP based on old MHE solution

            % read inputs
            X = sol.X;
            W = sol.W;
            U = input;

            % warmstart
            if size(W,2)<N 
                i = 1; % FIE: add element
            else 
                i = 2; % MHE: delete, shift, add element
            end
            warmstart.X = [X(:,i:end) p.f(X(:,end),U,zeros(p.q,1))];
            warmstart.W = [W(:,i:end) zeros(p.q,1)];
        end
        
        function [solution]= solve(solver,warmstart,par,Z)
        %   Solve NLP using given data

            % Read inputs
            X = warmstart.X;
            W = warmstart.W;
            U = par.U;
            Y = par.Y;
            Xp = par.Xp;
            Pp = par.Pp;
            N = size(W,2);
            Nx = size(X,1);
            Nw = size(W,1);

            % constraints
            b_X = repmat(Z.x,N+1,1);
            b_W = repmat(Z.w,N,1);
            b_V = repmat(Z.v,N+1,1);
            bx = [b_X; b_W];
            bg = [zeros(N*Nx,2);b_V];
           
            % Solve NLP
            nlpsol_x0 = vertcat(reshape(X,numel(X),1),reshape(W,numel(W),1));
            nlpsol_p = vertcat(reshape(U,numel(U),1),reshape(Y,numel(Y),1),...
                Xp,reshape(Pp,numel(Pp),1));
            res = solver(...
                'p',nlpsol_p,...
                'x0',nlpsol_x0,...
                'lbg',bg(:,1),...
                'ubg',bg(:,2),...
                'lbx',bx(:,1),...
                'ubx',bx(:,2));

            
            % Get solution
            sol_x = full(res.x);
            solution.X = reshape(sol_x(1:Nx*(N+1)),Nx,N+1);
            solution.W = reshape(sol_x(Nx*(N+1)+1:end),Nw,N);
            solution.f = full(res.f);
        end


    end
end