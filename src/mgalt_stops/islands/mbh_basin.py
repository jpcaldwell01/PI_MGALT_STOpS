# FORM: [f_best_return,x_star_best_return,f_trans_best_return,neval] = ...
#       MGALT_MBH_basin(BOD,CONST,OPT,OPT_algo,VAR,f_current,x_current,...
#       f_trans_current,num_mig,count_MBH,loop)
#
# |-----------------------------------------------------------------------
# |
# | NOTES:
# |     -This function works alongside the "MGALT_MBH_function" to 
# |     search for basins if feasibility is detected. 
# |
# |-----------------------------------------------------------------------
# |
# | INPUTS:
# |     -BOD                (1,1)       [struct]        [unitless]
# |         A struct containing information pertaining to the planetary
# |         bodies. Contains list of bodies, launch windows and ToF, and 
# |         planetary R/V/JD vectors. This struct has dynamic fields and 
# |         will adapt to contain only the necesary information
# |     -CONST              (1,1)       [struct]        [unitless]
# |         A struct containing constants used in the calcs. Contains
# |         values for AU, TU, Sun (rad/mu/rp) and (rad/mu/rp/SOI/per) 
# |         for any bodies used in the optimization scheme. This is a 
# |         dynamic struct and will adapt to contain only the necesary 
# |         information
# |     -OPT                (1,1)       [struct]        [unitless]
# |         A struct containing constants user options. Contains the save 
# |         folder, ToF values, and more structs containing informaiton 
# |         for the island model, cost parameters, weighting parameters, 
# |         and all of the islands used in the optimization process
# |     -OPT_algo           (1,1)       [struct]        [unitless]
# |         MBH option parameters. For a full explination of these 
# |         parameters, see 
# |         "Algorithms/Algorithm_Parameters/parametersMBH.m"
# |     -VAR                (1,1)       [struct]        [unitless]
# |         A struct containing the variable limits
# |     -f_current      	(1,1)       [float]         [unitless]
# |         The respective cost of 'x_current'
# |     -x_current       	(1,Nvar)    [float]         [unitless]
# |         The initial population which will be evaluated by the solver
# |     -f_trans_current 	(1,transfers) [float]       [unitless]
# |         The cost of each transfer leg of 'x_current'
# |     -num_mig            (1,1)       [int]           [unitless]
# |         The current migration number
# |     -count_MBH          (1,1)       [int]           [unitless]
# |         The current MBH island number
# |     -loop               (1,1)       [int]           [unitless]
# |         The current loop number
# |         This is if the function is solving an initial set of members 
# |         or a secondary set of members generated from MGALT_MBH_cluster
# |
# |-----------------------------------------------------------------------
# |
# | OUTPUTS:
# |     -f_best_return    	(1,1)       [float]         [unitless]
# |         The best respective cost all x_star explored in the basin
# |     -x_star_best_return	(1,Nvar)    [float]         [unitless]
# |         The best respective member of all x_star explored in the basin
# |     -f_trans_best_return (1,transfers) [float]      [unitless]
# |         The cost of each transfer leg of 'x_star_best_return'
# |     -neval              (1,1)       [int]           [unitless]
# |         The number of members evaluated while exploring the basin
# |
# |-----------------------------------------------------------------------
# |
# | MISC:
# |
# |-----------------------------------------------------------------------

from mgalt_stops.solvers import indirect as MGALT_IN_FBSM_2D
from mgalt_stops.solvers import direct as MGALT_DIR_FBSM_2D
from mgalt_stops.islands.mbh_feasible import MGALT_MBH_isFeasible
from mgalt_stops.islands.mbh_randomize import MGALT_MBH_randomize

def MGALT_MBH_basin(bod,const,opts,opt_algo,var,f_current,x_current,f_trans_current,num_mig,count_MBH,loop):
    
    ## Initialize
    
    # Number of loop
    per_feas = opt_algo['per_feas'][num_mig]	# Feasibility percentage for SOI
    per_rand = opt_algo['per_rand'][num_mig]	# Random percentage for generating new results
    if loop == 1:
        num_iter_basin = opt_algo['N1_Inner']     	# Number of iterations for the inner loop
    elif loop == 2:
        num_iter_basin = opt_algo['N2_Inner']   	# Number of iterations for the inner loop
        per_rand = per_rand/2
    
    # ***1.0 Pre-allocate/Random point***
    # The search is monotonic, so the current member is always the best so far
    f_current = 1*f_current
    x_current = 1*x_current
    f_trans_current = 1*f_trans_current
    
    N_not_improve = 0
    neval = 0
    
    if opts['solver'] == 'MGALT_IN_FBSM_2D':
        feval = getattr(MGALT_IN_FBSM_2D,'MGALT_IN_FBSM_2D')
    elif opts['solver'] == 'MGALT_DIR_FBSM_2D':
        feval = getattr(MGALT_DIR_FBSM_2D,'MGALT_DIR_FBSM_2D')
    
    ## Search Basin
    
    # ***4.0 If x_star is feasible***
    while N_not_improve < num_iter_basin:
    
        neval = neval+1
    
        # ***4.1 Generate x_prime***
        # Generate x_prime by randomly perturbing x_current
        x_prime = MGALT_MBH_randomize(bod,opts,var,x_current,per_rand)
        x_prime = x_prime.flatten()
        
        # ***4.2 Run NLP to find x_star***
        # Run the NLP problem solver to find x_star using the initial guess x0
        [f_prime,plot_vars_prime,f_trans_prime] = feval(x_prime,bod,const,opts,var)
        if opts['parallel'] == 'n': # Parallel workers would print over each other
            ll_Basin = print('\r','      Test: ',N_not_improve+1,'/',num_iter_basin,end='')
    
        # ***4.3 Check x_star feasibility***
        # If x_star is a feasible point AND the cost for x_star is lower than x_current
        feasible = MGALT_MBH_isFeasible(bod,const,opts,opt_algo,var,plot_vars_prime,per_feas)[0]
        if opt_algo['feas_check'](feasible):
    
            # The nested "if" loop is used to prevent the error "Operands to the 
            # || and && operators must be convertible to logical scalar values."
            if (f_prime < f_current):
    
                # The current stuff is now the perturbed stuff
                f_current = 1*f_prime
                x_current = 1*x_prime
                f_trans_current = 1*f_trans_prime
    
                # Reset the not_improve conditions and change the percent
                # modifiers
                N_not_improve = 0
                per_feas = per_feas/2
                per_rand = per_rand/2
    
            else:
                # Add onto the not improve
                N_not_improve = N_not_improve+1
    
        else:
            # Add onto the not improve
            N_not_improve = N_not_improve+1    
    
    # ***5.0 Find the problem solution***
    return f_current,x_current,f_trans_current,neval

