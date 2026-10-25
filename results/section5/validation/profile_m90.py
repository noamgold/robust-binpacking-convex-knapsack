import cProfile, pstats, sys, io
sys.path.insert(0, '/home/rokachda/binpacking_summer_project/src')
import section5_experiments as s5
import sos2, rebpp

rebpp.TAU0, rebpp.TAU1 = 0.1, 0.05
rebpp.SYMBREAK, rebpp.VALIDINEQ = True, True
rebpp.TIME_LIMIT = 180
rebpp.opt.options["Threads"] = 32
sos2.pe = s5.PyomoWithOptions(sos2.pe, s5.SEP_OPTIONS, [])
stats = dict(sep_calls=0, sep_time_total=0.0, sep_time_max=0.0, sep_max_shortfall=0.0, sep_shortfall_calls=0)
rebpp.convex_pw_knapsack_wrapper = s5.make_separation(sos2.bigm_gurobi, stats, rebpp)
a_bar, a_hat, V, c, Omega, _ = s5.song_instance(20, 90, 8)
prof = cProfile.Profile()
prof.enable()
res = rebpp.solve_instance(a_bar, a_hat, V, c, Omega, 180)
prof.disable()
print('iterations', res[5], 'runTime', res[2], 'masterTime', res[3])
s = io.StringIO()
pstats.Stats(prof, stream=s).sort_stats('cumulative').print_stats(30)
print(s.getvalue())
