#!/usr/bin/env python3

# Arguments:
# -h: help, -v: verbose mode -l testing level, -m mpi-tasks, -d sw4-exe-dir -t omp-threads

import os, sys, argparse, subprocess
from pathlib import Path
from tempfile import mkdtemp

import fp32_matched

import level2_fp32

#----(Currently not used)--------------------------------------------
def run_checks(checks):
    fail = False
    for elem in checks:
        pass_check = (checks[elem][0] > checks[elem][1])
        print("%(check)s    tolerance: %(tol)f   calculated: %(val)f    pass: %(pass)s" %
                {"check": elem, "tol": checks[elem][0], "val": checks[elem][1], "pass": pass_check})
        if not pass_check: fail = True
    return fail

#------------------------------------------------
def compare_one_line(base_file_name, test_file_name, errTol, absErrLimit, lineNum, verbose):

    success = True

    base_file = open(base_file_name)
    test_file = open(test_file_name)
    base_data = base_file.readlines() #reads all lines in the file
    test_data = test_file.readlines()

    # tmp
    #print('base_data file:', base_data)
    #print('test_data file:', test_data)

    base_file.close()
    test_file.close()
    if len(base_data) != len(test_data):
        print("WARNING: " + base_file_name + " and " + test_file_name + " are different lengths.")

    # for twilight tests, compare the 3 numbers on the last line of each file
    base_line = base_data[lineNum]
    test_line = test_data[lineNum]
    #print('base_line=', base_line)
    #print('test_line=', test_line)

    base_data = base_line.split() #base_data is a list of strings
    test_data = test_line.split()
    #print('base_data=', base_data)
    #print('test_data=', test_data)

    base_num = [float(x) for x in base_data] #base_num is a list of floats
    test_num = [float(x) for x in test_data]
    #print('base_num=', base_num);
    #print('test_num=', test_num);

    try:
        for jj in range(len(base_data)):
            t0 = test_num[jj]
            b0 = base_num[jj]
            re0 = 0
            if abs(b0) > absErrLimit: 
                re0 = abs(b0-t0)/abs(b0)
            else:
                re0 = abs(b0-t0)

            if verbose or re0 > errTol:
                print('INFO: compare_one_line: col=', jj, 'test=', t0, 'base=', b0, 'err=', re0);

            if re0 > errTol:
                print('ERROR: compare_one_line: err=', re0, '> tolerance=', errTol)
                success = False
            # end if
        # end for
    except:
        success = False

    base_file.close()
    test_file.close()
    
    return success

#------------------------------------------------
def compare_energy(test_file_name, errTol, verbose):

    success = True;

    f = open(test_file_name)

    Lnum=0;
    for line in f:
        Lnum = Lnum+1;
        if Lnum <= 3:
            thisEnergy = float(line);
            thirdEnergy = thisEnergy;
            if verbose and Lnum == 3:
                print('INFO: compare_energy: Ref. Energy =', thirdEnergy);

        else:
            prevEnergy = thisEnergy;
            thisEnergy = float(line);
# relative change from previous energy
            diff0 = (thisEnergy - prevEnergy)/thirdEnergy;

            if diff0 > errTol:
                print('ERROR: compare_energy: line =', Lnum, 'prev =', prevEnergy, 'this =', thisEnergy, 'rel diff =', diff0, '> tolerance=', errTol);
                success = False
                break            
            # end if
        # end if
    # end for
    if (Lnum < 4):
        print("ERROR: compare_energy: Less than 4 lines in the energy log!");
        success=False;
    elif verbose:
        print('INFO: compare_energy: line =', Lnum, 'prev =', prevEnergy, 'this =', thisEnergy, 'rel diff =', diff0);

    f.close()
    
    return success

#------------------------------------------------
def guess_mpi_cmd(mpi_tasks, omp_threads, cpu_allocation, verbose):
    if verbose: print('os.uname=', os.uname())
    node_name = os.uname()[1]
    if verbose: print('node_name=', node_name)
    sys_name = os.uname()[0]
    if verbose: print('sys_name=', sys_name)


    if 'quartz' in node_name:
        if omp_threads<=0: omp_threads=2;
        if mpi_tasks<=0: mpi_tasks = int(36/omp_threads)
        # the following setting is needed to combine h5py and subprocess.run on LC
        os.environ["PSM2_DEVICES"] = ""
        if cpu_allocation == "":
           mpirun_cmd="srun -ppdebug " + " -n " + str(mpi_tasks) + " -c " + str(omp_threads)
        else:
           mpirun_cmd="srun -ppdebug " + " -A " + cpu_allocation + " -n " + str(mpi_tasks) + " -c " + str(omp_threads)
    elif 'cab' in node_name:
        if omp_threads<=0: omp_threads=2;
        if mpi_tasks<=0: mpi_tasks = int(16/omp_threads)
        mpirun_cmd="srun -ppdebug -n " + str(mpi_tasks) + " -c " + str(omp_threads)
    elif 'nid' in node_name: # the cori knl nodes are called nid
        if omp_threads<=0: omp_threads=4;
        if mpi_tasks<=0: mpi_tasks = int(64/omp_threads) # for KNL nodes, use 64 hardware cores per node
        sw_threads = 4*omp_threads # Cori uses hyperthreading by default
        if mpi_tasks<=0: mpi_tasks = int(32/omp_threads) # for Haswell nodes
        sw_threads = omp_threads 
        mpirun_cmd="srun --cpu_bind=cores -n " + str(mpi_tasks) + " -c " + str(sw_threads)
    elif 'fourier' in node_name:
        if omp_threads<=0: omp_threads=1;
        if mpi_tasks<=0: mpi_tasks = 4
        mpirun_cmd="mpirun -np " + str(mpi_tasks)
    elif 'batch' in node_name: # for summit
        if omp_threads<=0: omp_threads=7;
        if mpi_tasks<=0: mpi_tasks = 6
        mpirun_cmd="jsrun -a1 -c7 -r6 -l CPU-CPU -d packed -b packed:7 -n " + str(mpi_tasks)
        mpirun_cmd="jsrun -a1 -c7 -g1 -l CPU-CPU -d packed -b packed:7 -M -gpu -n " + str(mpi_tasks)
    elif 'rzansel' in node_name:
        os.environ["PSM2_DEVICES"] = ""
        if mpi_tasks<=0: mpi_tasks = 4
        mpirun_cmd="lrun -T4 -M -gpu"
    elif 'lassen' in node_name:
        os.environ["PSM2_DEVICES"] = ""
        if mpi_tasks<=0: mpi_tasks = 4
        mpirun_cmd="lrun -T40 "
    # add more machine names here
    elif 'Linux' in sys_name:
        if omp_threads<=0: omp_threads=1;
        if mpi_tasks<=0: mpi_tasks = 1
        mpirun_cmd="mpirun -np " + str(mpi_tasks)
    elif 'Darwin' in sys_name:
        if omp_threads<=0: omp_threads=1;
        if mpi_tasks<=0: mpi_tasks = 4
        mpirun_cmd="mpirun -np " + str(mpi_tasks)
    else:
        #default mpi command
        if omp_threads<=0: omp_threads=1;
        if mpi_tasks<=0: mpi_tasks = 1
        mpirun_cmd="mpirun -np " + str(mpi_tasks)

    return mpirun_cmd

#------------------------------------------------
def main_test(sw4_exe_dir="optimize_mp", pytest_dir ="none", testing_level=0, mpi_tasks=0, omp_threads=0, cpu_allocation="", verbose=False, usehdf5=4, geodynbc=0, fp32_anchor=None, fp32_reference=None):

    assert sys.version_info >= (3,5) # named tuples in Python version >=3.3

    if fp32_anchor is not None:
        fp32_anchor = os.path.abspath(fp32_anchor)

    sep = '/'
    if pytest_dir == "none":
        pytest_dir = os.getcwd()

    pytest_dir_list = pytest_dir.split(sep)
    sw4_base_list = pytest_dir_list[:-1] # discard the last sub-directory (pytest)

    sw4_base_dir = sep.join(sw4_base_list)
    optimize_dir =  sw4_base_dir + sep + sw4_exe_dir
    reference_dir = pytest_dir + '/reference'

    # make sure the directories are there
    if not os.path.isdir(sw4_base_dir):
        print("ERROR: directory", sw4_base_dir, "does not exists")
        return False
    if not os.path.isdir(optimize_dir):
        print("ERROR: directory", optimize_dir, "does not exists (HINT: use -d 'sw4_exe_dir' or -p 'pytest_dir')")
        return False
    if not os.path.isdir(reference_dir):
        print("ERROR: directory", reference_dir, "does not exists")
        return False
    
    if verbose: print('pytest_dir =', pytest_dir)
    if verbose: print('sw4_base_dir =', sw4_base_dir)
    if verbose: print('optimize_dir =', optimize_dir)          
    if verbose: print('reference_dir =', reference_dir)          
    
    sw4_exe = optimize_dir + '/sw4'

    #print('sw4-exe = ', sw4_exe)

    # make sure sw4 is present in the optimize dir
    if not os.path.isfile(sw4_exe):
        print("ERROR: the file", sw4_exe, "does not exists (DID YOU FORGET TO BUILD SW4?)")
        return False

    # guess the mpi run command from the uname info
    mpirun_cmd=guess_mpi_cmd(mpi_tasks, omp_threads, cpu_allocation, verbose)

    sw4_mpi_run = mpirun_cmd + ' ' + sw4_exe
    if (omp_threads>0):
        os.putenv("OMP_NUM_THREADS", str(omp_threads))

    if verbose: print('sw4_mpi_run = ', sw4_mpi_run)

    num_test=0
    num_pass=0
    num_fail=0
    num_skip=0
    matched = None
    loh_consistency = None
    geodyn_consistency = None
    fp32_run = False
    if fp32_reference is not None:
        try:
            matched = fp32_matched.MatchedFP32(fp32_reference)
        except (OSError, ValueError) as exc:
            print("ERROR: invalid FP64 archive: {}".format(exc))
            return False

    all_dirs = ['energy', 'energy', 'energy', 'energy',
                'meshrefine', 'meshrefine', 'meshrefine',
                'attenuation', 'attenuation', 'pointsource',
                'twilight', 'twilight', 'lamb',
                'curvimeshrefine', 'curvimeshrefine', 'curvimeshrefine','curvimeshrefine',
                'geodynbc','geodynbc',
                'hdf5', 'hdf5', 'hdf5']

    all_cases = ['energy-nomr-2nd', 'energy-mr-4th', 'energy-mr-sg-order2', 'energy-mr-sg-order4', 'refine-el', 'refine-att', 'refine-att-2nd', 'tw-att', 'tw-topo-att', 'pointsource-sg', 'flat-twi', 'gauss-twi', 'lamb','gausshill-el','gauss-sg-mr','energy','gausshill-att','loh1-h100-mr-whi','loh1-h100-mr-geodynbc','loh1-h100-mr-hdf5','loh1-h100-mr-hdf5-sfile', 'loh1-h100-mr-restart-hdf5']
    
    all_results =['energy.log', 'energy.log', 'energy.log', 'energy.log', 'TwilightErr.txt', 'TwilightErr.txt', 'TwilightErr.txt', 'TwilightErr.txt', 'TwilightErr.txt', 'PointSourceErr.txt', 'TwilightErr.txt', 'TwilightErr.txt', 'LambErr.txt','TwilightErr.txt','TwilightErr.txt','energy.log','TwilightErr.txt','whi.log','geodynbc.log','hdf5.log','hdf5-sfile.log', 'hdf5-restart.log']
    num_meshes =[1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1] # default number of meshes for level 0

    # add more tests for higher values of the testing level
    if testing_level == 1:
        num_meshes =[1, 1, 1, 1, 2, 2, 2, 3, 2, 2, 3, 3, 2, 2, 2, 1, 2, 1, 1, 1, 1, 1]
    elif testing_level == 2:
        num_meshes =[1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 1, 3, 1, 1, 1, 1, 1]

    
    print("Running all tests for level", testing_level, "...")
    # run all tests
    for qq in range(len(all_dirs)):
   
        test_dir = all_dirs[qq]
        base_case = all_cases[qq]
        result_file = all_results[qq]

        # skip tests if specified with cmd options
        if ('hdf5' not in base_case and usehdf5 != 4 and usehdf5 != 0) or \
           (base_case == 'loh1-h100-mr-hdf5' and usehdf5 != 4 and usehdf5 != 1) or \
           (base_case == 'loh1-h100-mr-hdf5-sfile' and usehdf5 != 4 and usehdf5 != 2) or \
           (base_case == 'loh1-h100-mr-restart-hdf5' and usehdf5 != 4 and usehdf5 != 3) or \
           (base_case == 'loh1-h100-mr-whi' and geodynbc != 1) or \
           (base_case == 'loh1-h100-mr-geodynbc' and geodynbc != 1):

            num_skip = num_skip+1
            num_test = num_test+1
            print('Test #', num_test, "Input file:", base_case+'-'+str(1)+'.in', 'SKIPPED')
        else:
 
            #make a local test directory
            if not os.path.exists(test_dir):
                os.mkdir(test_dir)

            os.chdir(test_dir) # change to the new local directory

            # put all test cases in a list and add a for loop for each test_dir
            for ii in range(num_meshes[qq]):
                num_test = num_test+1
            
                case_dir = base_case + '-' + str(ii+1)
                test_case = case_dir + '.in'
                if verbose: 
                    print('Starting test #', num_test, 'in directory:', test_dir, 'with input file:', test_case)

                sw4_input_file = reference_dir + sep + test_dir + sep + test_case
                #print('sw4_input_file = ', sw4_input_file)

                # sw4_stdout_file = case_dir + '.out'
                
                local_dir = pytest_dir + sep + test_dir
                #print('local_dir = ', local_dir)
                # pipe stdout and stderr to a temporary file
                run_cmd = mpirun_cmd.split() + [
                    sw4_exe,
                    sw4_input_file
                ]

                matched_case = matched is not None and fp32_matched.applies(case_dir)
                output = Path(case_dir, result_file)
                before_run = fp32_matched.output_stamp(output) if matched_case else None
                field_directory = None
                solver_options = {}
                if matched_case and case_dir in fp32_matched.FIELD_CASES:
                    field_directory = Path(mkdtemp(prefix=case_dir + "-fields-", dir=os.getcwd())).resolve()
                    solver_options["env"] = dict(os.environ, SW4_FP32_CURVED_FIELDS=str(field_directory))
                check_loh = matched is not None and result_file in (
                    'hdf5.log', 'hdf5-sfile.log', 'hdf5-restart.log')
                if check_loh:
                    from loh1_consistency import Loh1Consistency, product_stamps
                    if loh_consistency is None:
                        loh_consistency = Loh1Consistency()
                    loh_before = product_stamps()
                check_geodyn = matched is not None and result_file in ('whi.log', 'geodynbc.log')
                if check_geodyn and result_file == 'geodynbc.log':
                    from fp32_geodyn import FILES
                    geodyn_before = {name: fp32_matched.output_stamp(Path(case_dir, name))
                                     for name in FILES}
                sw4_stdout_file = open(case_dir + '.out', 'wt')
                sw4_stderr_file = open(case_dir + '.err', 'wt')

                # pipe stdout and stderr to a temporary file
#                run_cmd = sw4_mpi_run + ' ' + sw4_input_file + ' >& ' + sw4_stdout_file

                # run sw4
                run_dir = os.getcwd()
                if verbose:
                    print('Running sw4 from directory:', run_dir)
                    print('run_cmd=', run_cmd)

# assign     OMP_NUM_THREADS
                status = subprocess.run(
                    run_cmd,
                    stdout=sw4_stdout_file,
                    stderr=sw4_stderr_file,
                    **solver_options
                )

                sw4_stdout_file.close()
                sw4_stderr_file.close()

                # status = os.system(run_cmd)
                # if status!=0:
                #     print('ERROR: Test', test_case, ': sw4 returned non-zero exit status=', status, 'aborting test')
                #     print('run_cmd=', run_cmd)
                #     print("DID YOU USE THE CORRECT SW4 EXECUTABLE? (SPECIFY DIRECTORY WITH -d OPTION)")
                #     return False # bail out

                if status.returncode!=0:
                    print('ERROR: Test', test_case, ': sw4 returned non-zero exit status=', status.returncode, 'aborting test')
                    print('run_cmd=', run_cmd)
                    print("DID YOU USE THE CORRECT SW4 EXECUTABLE? (SPECIFY DIRECTORY WITH -d OPTION)")
                    return False # bail out


                ref_result = reference_dir + sep + test_dir + sep + case_dir + sep + result_file
                #print('Test #', num_test, 'output dirs: local case_dir =', case_dir, 'ref_result =', ref_result)


                try:
                    fp32_config = level2_fp32.case_config(
                        test_dir, test_case, sw4_exe, pytest_dir, case_dir + '.out', fp32_anchor
                    )
                    angles = (level2_fp32.station_angles(fp32_config[1])
                              if fp32_config is not None and (test_dir, test_case) == level2_fp32.LOH1_CASE
                              else None)
                except (OSError, ValueError, KeyError, TypeError) as exc:
                    print('Test #', num_test, 'Input file:', test_case, 'FAILED')
                    print('Invalid FP32 comparison provenance: {}'.format(exc))
                    num_fail += 1
                    continue

                fp32_case = False
                matched_log = Path(case_dir + '.out')
                if matched_case or check_geodyn:
                    try:
                        fp32_case = fp32_matched.wavefield_width(
                            matched_log.read_text(errors="replace")) == 4
                        fp32_run = fp32_run or fp32_case
                    except (OSError, ValueError) as exc:
                        print('Invalid FP32 comparison: {}'.format(exc))
                        print('Test #', num_test, 'Input file:', test_case, 'FAILED')
                        num_fail += 1
                        fp32_run = True
                        continue
                if fp32_case and matched_case:
                    try:
                        if fp32_matched.output_stamp(output) == before_run:
                            raise ValueError("Missing or stale solver output: {}".format(output))
                        matched.compare(
                            case_dir, Path(sw4_input_file), Path(ref_result), output, matched_log,
                            lambda anchor, line: compare_one_line(
                                ref_result, anchor, 1e-5, 1e-10, line, verbose),
                            fields=field_directory,
                        )
                        success = True
                    except (OSError, ValueError, ArithmeticError) as exc:
                        print('Invalid FP32 comparison: {}'.format(exc))
                        success = False
                elif result_file == 'whi.log':
                    import verify_geodynbc
                    success = True
                    verify_geodynbc.whiwriter(pytest_dir)
                    if fp32_case:
                        from fp32_geodyn import GeodynFP32
                        try:
                            geodyn_consistency = GeodynFP32(matched.archive)
                            geodyn_consistency.verify_source(Path(sw4_input_file), matched_log)
                        except (OSError, KeyError, ValueError, ArithmeticError) as exc:
                            print('Invalid FP32 GeoDyn source: {}'.format(exc))
                            success = False
                elif result_file == 'geodynbc.log':
                    import verify_geodynbc
                    if fp32_case:
                        try:
                            if geodyn_consistency is None:
                                raise ValueError('Missing FP32 GeoDyn source stage')
                            geodyn_consistency.verify_receiver(Path(sw4_input_file), matched_log, geodyn_before)
                            success = True
                        except (OSError, KeyError, ValueError, ArithmeticError) as exc:
                            print('Invalid FP32 GeoDyn receiver: {}'.format(exc))
                            success = False
                    else:
                        success = verify_geodynbc.verify(pytest_dir, 1e-5)
                elif result_file == 'hdf5.log':
                    import verify_hdf5
                    success = True
                    sw4_stdout_file_tmp = open(case_dir + '.out', 'r')
                    for line in sw4_stdout_file_tmp:
                        if "Error" in line or "not compiled with HDF5" in line or "without sw4 compiled with HDF5" in line:
                            success = False
                            print('  SW4 is not compiled with HDF5 library!')
                            break;
                    sw4_stdout_file_tmp.close()
                    if success == True:
                        success = verify_hdf5.verify(pytest_dir, 1e-5, angles)
                        if success and check_loh and angles is not None:
                            try:
                                loh_consistency.check(case_dir, Path(sw4_input_file), matched_log, loh_before)
                            except (OSError, KeyError, ValueError, TypeError) as exc:
                                print("Invalid FP32 LOH1 control: {}".format(exc))
                                success = False
                            fp32_run = True
                elif result_file == 'hdf5-sfile.log' or result_file == 'hdf5-restart.log':
                    import verify_hdf5
                    success = True
                    sw4_stdout_file_tmp = open(case_dir + '.out', 'r')
                    for line in sw4_stdout_file_tmp:
                        if "Error" in line or "not compiled with HDF5" in line or "without sw4 compiled with HDF5" in line:
                            success = False
                            print('  SW4 is not compiled with HDF5 library!')
                            break;
                    sw4_stdout_file_tmp.close()
                    if success == True:
                        try:
                            fp32_loh = check_loh and fp32_matched.wavefield_width(
                                matched_log.read_text(errors="replace")) == 4
                            if fp32_loh:
                                loh_consistency.check(case_dir, Path(sw4_input_file), matched_log, loh_before)
                                fp32_run = True
                            else:
                                success = verify_hdf5.verify_sac_image(pytest_dir, 1e-5)
                        except (OSError, KeyError, ValueError, TypeError) as exc:
                            print("Invalid FP32 LOH1 consistency: {}".format(exc))
                            success = False
                            fp32_run = True
                elif result_file == 'energy.log':
                    success = compare_energy(case_dir + sep + result_file, 1e-10, verbose)
                elif fp32_config is not None and (test_dir, test_case) == level2_fp32.REFINE_CASE:
                    success = level2_fp32.compare_refine_att(
                        ref_result, case_dir + sep + result_file, fp32_config[1]["fp64_attenuation"]
                    )
                else:
                    # compare output with reference result (always compare the last line)
                    success = compare_one_line(ref_result , case_dir + sep + result_file, 1e-5, 1e-10, -1, verbose)
                    if success and 'attenuation' in test_dir:
                        # also compare the 3rd last line in the files
                        success = compare_one_line(ref_result , case_dir + sep + result_file, 1e-5, 1e-10, -3, verbose)

                if success:        
                    print('Test #', num_test, "Input file:", test_case, 'PASSED')
                    num_pass += 1
                else:
                    print('Test #', num_test, "Input file:", test_case, 'FAILED')
                    num_fail += 1
                
            os.chdir('..') # change back to the parent directory
            # end for ii in range(num_meshes[qq]):

        # end for qq in all_dirs[qq]

    # end for all cases in the test_dir
    print('Out of', num_test, 'tests,', num_fail, 'failed,', num_pass, 'passed, and', num_skip, 'skipped')
    # Preserve the legacy status contract outside the matched FP32 run.
    return num_fail == 0 if fp32_run else True
    
#------------------------------------------------
if __name__ == "__main__":
    assert sys.version_info >= (3,5) # named tuples in Python version >=3.3
    # default arguments
    testing_level=0
    verbose=False
    usehdf5=4
    geodynbc=0
    mpi_tasks=0 # machine dependent default
    omp_threads=0 #no threading by default
    cpu_allocation=""

    parser=argparse.ArgumentParser()
    parser.add_argument("-v", "--verbose", help="increase output verbosity", action="store_true")
    parser.add_argument("-l", "--level", type=int, choices=[0, 1, 2], 
                        help="testing level")
    parser.add_argument("-m", "--mpitasks", type=int, help="number of mpi tasks")
    parser.add_argument("-t", "--ompthreads", type=int, help="number of omp threads per task")
    parser.add_argument("-d", "--sw4_exe_dir", help="name of directory for sw4 executable", default="optimize_mp")
    parser.add_argument("-p", "--pytest_dir", help="full path to the directory of pytest (/path/sw4/pytest)", default="none")
    parser.add_argument("-u", "--usehdf5", type=int, choices=[0, 1, 2, 3, 4], help="run HDF5 tests with, 0 no HDF5, 1 first HDF5 case, 2 second case,..., 4 all cases")
    parser.add_argument("-g", "--geodynbc", type=int, choices=[0, 1], help="run Geodynbc tests with, 0 skip, 1 both cases")
    parser.add_argument("-A","--cpu_allocation", help="name of cpu bank/allocation",default="")
    parser.add_argument("--fp32-anchor", metavar="JSON",
                        help="use an explicitly registered FP32/FP64 build pair")
    parser.add_argument("--fp32-reference", metavar="DIRECTORY",
                        help="Use reviewed, matched FP64 outputs for selected FP32 checks")
    args = parser.parse_args()

    if args.usehdf5 == 0:
        usehdf5=0
    elif args.usehdf5 == 1:
        usehdf5=1
    elif args.usehdf5 == 2:
        usehdf5=2
    elif args.usehdf5 == 3:
        usehdf5=3
    elif args.usehdf5 == 4:
        usehdf5=4

    if args.geodynbc == 0:
        geodynbc=0
    elif args.geodynbc == 1:
        geodynbc=1

    if args.verbose:
        #print("verbose mode enabled")
        verbose=True
    if args.level:
        #print("Testing level specified=", args.level)
        testing_level = args.level
    if args.mpitasks:
        #print("MPI-tasks specified=", args.mpitasks)
        if args.mpitasks > 0: mpi_tasks=args.mpitasks
    if args.ompthreads:
        #print("OMP-threads specified=", args.ompthreads)
        if args.ompthreads > 0: omp_threads=args.ompthreads
    if args.pytest_dir:
        #print("sw4_exe specified=", args.sw4_exe)
        pytest_dir=args.pytest_dir
    if args.sw4_exe_dir:
        #print("sw4_exe_dir specified=", args.sw4_exe_dir)
        sw4_exe_dir=args.sw4_exe_dir
    if args.cpu_allocation:
        #print("cpu_allocation specified=", args.cpu_allocation)
        cpu_allocation=args.cpu_allocation

    if not main_test(sw4_exe_dir, pytest_dir, testing_level, mpi_tasks, omp_threads, cpu_allocation, verbose, usehdf5, geodynbc, args.fp32_anchor, fp32_reference=args.fp32_reference):
        print("test_sw4 was unsuccessful")
        sys.exit(-1)
