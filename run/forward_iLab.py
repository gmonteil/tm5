#!/usr/bin/env python

"""
G. Monteil, 15 May 2024: Basic script to do a forward run with TM5
"""

import sys
import os
import shutil
from omegaconf import OmegaConf
from argparse import ArgumentParser
from pathlib import Path
from loguru import logger
from pandas import Timestamp, Timedelta, date_range, concat
import tm5
from tm5.system import runcmd
from tm5.fitic import read_obs_table
def get_hostname():
    import socket
    hostname = socket.gethostname()
    return hostname


try:
    default_host = os.environ['TM5_HOST']
except KeyError:
    default_host = None #-- then it must be provided on command line!!

parser = ArgumentParser()
parser.add_argument('-b', '--build', action='store_true', default=False, help='Use this option to compile the code')
parser.add_argument('--build-only', action='store_true', default=False)
parser.add_argument('--build-dir',
                    help="""over-ride default build directory as it is defined in configuration file.""")
parser.add_argument('--rcfile-only', action='store_true', default=False, help="""only create the TM5 rcfile (nor compiling neither running TM5).""")
parser.add_argument('-m', '--host', default=default_host)
parser.add_argument('--trange',
                    metavar=('tstart','tend'),
                    nargs=2,
                    help="""whether to override simulation start/end time specified in the yaml file (strings must be parseable as pandas Timestamp).""")
parser.add_argument('--outdir',
                    help="""override top-level experiment (output) directory as defined in configuration file.""")
# parser.add_argument('--expdir',
#                     help="""over-ride top-level experiment (output) directory as defined in configuration file.""")
parser.add_argument('--obsfile',
                    help="""whether to override the observations file used to create the departures for the adjoint run.""")
parser.add_argument('--tm5exec',
                    help="""specify an already compiled TM5 executablea as an *absolute* path, user is responsible to ensure it is consistent with the spatial settings of the provided yaml configuration file. NOTE, that the provided executable will *not* be used in case one of the options '--build' or --build-only' war provided, too!""")
parser.add_argument('--skip_emis_gen',
                    action='store_true',
                    help="""whether to skip emissions generation (use this option in case the emissions tag in the yaml configuration file points to a directory that already contains TM5 compliant daily emission files.""")
parser.add_argument('config_file')
args = parser.parse_args(sys.argv[1:])

#
#-- check yaml file exists
#
yaml_file = Path(args.config_file)
if not yaml_file.exists():
    msg = f"provided yaml file ***{str(yaml_file)}*** not accessible!"
    raise RuntimeError(msg)

#=====================================================
# -1. read configuration, potentially override part of the settings
#=====================================================
machine = args.host
platform = get_hostname()
dconf = OmegaConf.load(str(yaml_file))
#-- consistency
if machine is None:
    msg = f"no machein/host configuration provided and no default available"
    raise RuntimeError(msg)
elif not machine in dconf.keys():
    msg = f"selected machine -->{args.host}<-- not found in configuration file."
    raise RuntimeError(msg)
#-- override settings
if args.trange!=None:
    tstart, tend = args.trange
    dconf.run['start'] = tstart
    dconf.run['end']   = tend
if args.outdir!=None:
    outdir_sav = dconf[args.host].paths.output
    msg = f"setting experiment directory -->{args.outdir}<-- " \
        f"(overriding configuration file ==>{outdir_sav}<=="
    logger.info(msg)
    dconf[args.host].paths.output = args.outdir
if args.obsfile!=None:
    obsfile_sav = dconf.observations.file
    msg = f"setting observations file -->{args.obsfile}<-- " \
        f"(overriding entry in configuration file ==>{obsfile_sav}<=="
    logger.info(msg)
    dconf.observations.file = args.obsfile
# if args.expdir!=None: #-- note, expdir is currently set in selected machine/host
#     expdir_sav = dconf[args.host].paths.expdir
#     msg = f"setting experiment directory -->{args.expdir}<-- " \
#         f"(overriding configuration file ==>{expdir_sav}<=="
#     logger.info(msg)
#     dconf[args.host].paths.expdir = args.expdir
if args.build_dir!=None:
    dconf[machine].paths.build = args.build_dir
if platform!=None and 'platform' in dconf.run:
        if dconf.run.platform!=platform:
            msg = f"overriding dconf.run.platform, {dconf.run.platform} " \
                f"{platform}"
            logger.info(msg)
            dconf.run['platform'] = platform
if args.tm5exec!=None:
    if args.build or args.build_only:
        msg = f"discarding provided executable ***{args.tm5exec}*** " \
            f"because request for building it is also triggered via command line!"
        logger.warn(msg)
    else:
        exe = Path(args.tm5exec)
        if not exe.is_absolute():
            msg = f"provided executable must be an absolute path (-->{str(exe)}<--)"
            raise RuntimeError(msg)
        elif not exe.exists():
            msg = f"provided executable not found on sysstem (-->{str(exe)}<--)"
            raise RuntimeError(msg)
        else:
            dconf.run.paths['tm5exec'] = str(exe)

#
#-- adapt obsfile
#
# if 'observations' in dconf:
# if dconf.observations.file.find('%Y-%m-%d')>0:
    # date_end = Timestamp(dconf.run.end) #-- end-of-simulation (yyyymmddT00:00:00)
    # date_obs = date_end - Timedelta(days=1)
    # dconf.observations.file = date_obs.strftime(dconf.observations.file)

# OmegaConf.save(config=dconf, f='xxx.yml')
# sys.exit(0)

#=====================================================
# 0. create pre-processor instance
#=====================================================
tm = tm5.TM5(dconf, host=args.host)

#=====================================================
# 1. Build the model
#=====================================================
if args.build or args.build_only and not args.rcfile_only:
    #-- NOTE: if a TM5 executable was specified on invocation
    #         (option --tm5exec) this will be handled within tm.build
    tm.build() #--
    #-- save yaml file (to allow backtracing how the built was done)
    dst = Path(tm.dconf.build.directory) / 'tm5.yaml'
    OmegaConf.save(config=dconf, f=str(dst))
    
    if args.build_only:
        logger.info(f"TM5 compilation done, exiting now")
        sys.exit()

# =====================================================
# 1.5 Setup the observations
# =====================================================
if 'observations' in tm.dconf:
    observations_table = []
    for day in date_range(tm.start, tm.end, freq='1D'):
        obsfile = day.strftime(tm.dconf.observations.file)
        if Path(obsfile).exists():
            observations_table.append(read_obs_table(obsfile))
    observations_table = concat(observations_table).sort_values('time')
    tm.setup_observations(observations_table)
    # observations_table.to_parquet('obstable.pq')
    
#=====================================================
# 2. Setup input files:
#=====================================================

# Fill in all the meteo-related rc-keys + download the meteo files (if needed)
tm.setup_meteo()

# Fill in the rc-keys related to run type and duration
tm.setup_run('forward')

# Set the keys related to regions
#TODO: check that the redgrid keys are handled ok!
tm.setup_regions()

# Set machine-dependent rc-keys?? ==> should be merged with something else ...
tm.setup_system()

# Set rc-keys for tracers (for the tracer-generic chem_params.F90 module)
tm.setup_tracers()

# Set the keys related to TM5 "output" modules (observations, ...)
tm.setup_output()

# Set the keys related to initial condition
tm.setup_iniconc()

# Set the emissions
#tm.setup_emissions()
logger.info(f"start emissions preparation...(skip_emis_gen={args.skip_emis_gen})")
tm.setup_emissions2(skip_emis_gen=args.skip_emis_gen)
logger.info(f"...emissions done.")

#=====================================================
# Write the rc-file
#=====================================================
rcf = tm.settings.write(Path(tm.dconf.run.paths.output) / 'forward.rc')

#=====================================================
# copy originating yaml file
#=====================================================
dst = Path(tm.dconf.run.paths.output) / yaml_file.name
dst = Path(tm.dconf.run.paths.output) / 'tm5.yaml'
# #-- copy2 tries to preserve file attributes (as far as possible)
# shutil.copy2(args.config_file, str(dst))
OmegaConf.save(config=dconf, f=str(dst))

#=====================================================
# Run TM5
#=====================================================
run_cmd = tm.dconf.run.run_cmd.split() + [str(rcf)]
if args.rcfile_only:
    msg = f"TM5 rcfile ***{str(rcf)}*** has been created"
    logger.info(msg)
    msg = f"...skipping run command \n-->{' '.join(run_cmd)}<--\n"
    logger.info(msg)
else:
    runcmd(run_cmd)
logger.info(f"regular program termination")
