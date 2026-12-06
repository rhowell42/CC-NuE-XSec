import datetime as dt
import os, time, sys, math, subprocess
from config.GRIDConfig import gridargs, anaargs
from tools import Utilities
import optparse

baseDir = os.path.dirname(os.path.abspath(__file__)) + "/../"
MacroName = baseDir.split("/")[-4]
MAT = os.environ["PLOTUTILSROOT"].split("/")[-2]
CONFIG = os.environ["PYTHONPATH"].split(":")[0].split("/")[-1]


def createTarball(outDir):
    found = os.path.isfile(outDir)
    if not found:
        cmd = "tar -czf %s -C %s %s" % (
            outDir,
            baseDir + "../",
            "{} {}".format(MacroName, MAT),
        )  # remove /Ana/CCNuE from baseDir bc want to tar the release.
        print(cmd)
        os.system(cmd)


def unpackTarball(mywrapper):
    mywrapper.write("cd $CONDOR_DIR_INPUT\n")

    mywrapper.write(
        "source /cvmfs/larsoft.opensciencegrid.org/spack-v0.22.0-fermi/setup-env.sh\n"
    )
    mywrapper.write("spack load root@6.28.12 arch=linux-almalinux9-x86_64_v3\n")
    mywrapper.write(
        "spack load cmake@3.27.9%gcc@11.4.1 arch=linux-almalinux9-x86_64_v3\n"
    )
    mywrapper.write("spack load gcc\n")
    mywrapper.write("spack load python@3.9.15\n")
    mywrapper.write(
        "spack load ifdhc-config@2.6.20%gcc@11.4.1 arch=linux-almalinux9-x86_64_v3\n"
    )
    mywrapper.write("spack load py-numpy@1.24.3%gcc@12.2.0\n")

    mywrapper.write("tar -xvzf {}\n".format(outdir_tarball.split("/")[-1]))
    mywrapper.write("export MINERVA_PREFIX=`pwd`/{}\n".format(MAT))
    mywrapper.write("pushd {}/bin\n".format(MAT))
    mywrapper.write("source setup.sh\n")
    mywrapper.write("popd\n")
    mywrapper.write("pushd {}\n".format(MacroName))
    mywrapper.write("source setup_ccnue.sh {}\n".format(CONFIG))
    mywrapper.write("export LD_LIBRARY_PATH=${ROOTSYS}/lib/root:${LD_LIBRARY_PATH}\n")

    mywrapper.write("popd\n")


def addBashLine(wrapper, command):

    wrapper.write("echo '---------------'\n")
    wrapper.write("echo '-------%s'\n" % command)
    wrapper.write("%s\n" % command)
    wrapper.write("echo '---------------'\n")


def submitJob(tupleName):

    wrapper_name = "grid_wrappers/%s/%s_wrapper.sh" % (processingID, tupleName)

    my_wrapper = open(wrapper_name, "w")
    my_wrapper.write("#!/bin/sh\n")
    unpackTarball(my_wrapper)

    my_wrapper.write("cd $CCNUEROOT/flux_studies\n")
    my_wrapper.write("export USER=$(whoami)\n")

    # my_wrapper.write( "python compute_flux.py  --%s  --nu_flavor e  --nu_helicity 1  --filelist ../file_option/playlist_mc%s_BigGeniep8.txt  --use_meta_tree  --calc_errors  --n_universes 1000  -o $CONDOR_DIR_HISTS/ME%s_12.root > $CONDOR_DIR_LOGS/%s_e_1-${PROCESS}.log\n" % (current,gridargs.playlist,gridargs.playlist,gridargs.playlist) )
    my_wrapper.write(
        "./run_compute_flux.sh %s mu -1 $CONDOR_DIR_HISTS > $CONDOR_DIR_LOGS/%s-mu-hel-1-${PROCESS}.log\n"
        % (gridargs.playlist, gridargs.playlist)
    )
    my_wrapper.write(
        "./run_compute_flux.sh %s mu 1 $CONDOR_DIR_HISTS > $CONDOR_DIR_LOGS/%s-mu-hel1-${PROCESS}.log\n"
        % (gridargs.playlist, gridargs.playlist)
    )
    my_wrapper.write(
        "./run_compute_flux.sh %s e 1 $CONDOR_DIR_HISTS > $CONDOR_DIR_LOGS/%s-e-hel1-${PROCESS}.log\n"
        % (gridargs.playlist, gridargs.playlist)
    )
    my_wrapper.write(
        "./run_compute_flux.sh %s e -1 $CONDOR_DIR_HISTS > $CONDOR_DIR_LOGS/%s-e-hel-1-${PROCESS}.log\n"
        % (gridargs.playlist, gridargs.playlist)
    )
    my_wrapper.write("exit $?\n")
    my_wrapper.close()

    os.system("chmod 777 %s" % wrapper_name)

    avoidReqs = (
        "--append_condor_requirements='(regexp(\".*fnpc7.*\",Machine) == FALSE)'"
    )
    cmd = (
        "jobsub_submit --group=minerva %s -l '+SingularityImage=\\\"/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-wn-el9:latest\\\"' -c has_avx2==True --resource-provides=usage_model=DEDICATED,OPPORTUNISTIC --role=Analysis --memory %dMB -f %s -d HISTS %s -d LOGS %s -N 1 --expected-lifetime=%dh  file://%s/%s"
        % (
            avoidReqs,
            gridargs.memory,
            outdir_tarball,
            outdir_hists,
            outdir_logs,
            36,
            os.environ["PWD"],
            wrapper_name,
        )
    )
    result = subprocess.run(
        cmd, shell=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
    )
    print(result.stdout, end="")
    failure_messages = (
        "Error: condor_submit exited with failed status code",
        "Failed to process job credential requests",
    )
    if result.returncode != 0 or any(
        message in result.stdout for message in failure_messages
    ):
        print("jobsub_submit failed", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    PNFS_switch = gridargs.PNFS_switch
    processingID = "%s_%s-%s" % (
        "generate_flux",
        dt.date.today(),
        dt.datetime.today().strftime("%H%M%S"),
    )
    outdir_hists = "/pnfs/minerva/%s/users/%s/%s_hists" % (
        PNFS_switch,
        os.environ["USER"],
        processingID,
    )
    os.system("mkdir -p %s" % outdir_hists)
    outdir_logs = "/pnfs/minerva/%s/users/%s/%s_logs" % (
        PNFS_switch,
        os.environ["USER"],
        processingID,
    )
    os.system("mkdir -p %s" % outdir_logs)
    os.system("mkdir -p grid_wrappers/%s" % processingID)
    outdir_tarball = (
        gridargs.tarball
        if gridargs.tarball
        else "/pnfs/minerva/resilient/tarballs/%s-%s.tar.gz"
        % (os.environ["USER"], processingID)
    )
    createTarball(outdir_tarball)

    cmdString = "CCNuE-%s-flux" % (gridargs.playlist)
    submitJob(cmdString)
