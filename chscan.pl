######### CHscan: clonal hematopoiesis (CH) mutation detection pipeline (compute1) ###########
##### contact: scao@wustl.edu ####

#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;
use File::Basename;
use File::Spec;

# ---- dependency globals ----
our $SW_J5_JID = '';   # somaticwrapper run-level report job (maf.rc)
our $J3_JID    = '';   # CH gene filter of the mutect2 maf
our $RC_J2_JID = '';   # rcwrapper run-level report job (vaf.summary.tsv)
our $J6_JID    = '';   # hotspot vaf filter + merge with the CH mutations
# --------------------------------

my $version = 1.2;

# color for logs / usage
my $yellow = "\e[33m";
my $green  = "\e[32m";
my $cyan   = "\e[36m";
my $red    = "\e[31m";
my $normal = "\e[0m";

(my $usage = <<OUT) =~ s/\t+//g;
CH mutation detection pipeline: tumor-only Mutect2 calling on normal/blood bams
(somaticwrapper), CH gene filtering, and readcount of CH hotspot mutations (rcwrapper)
Pipeline version: $version

$yellow     Usage: perl \$0 --bam --rdir --ref --users --groupname --step [--log --q --sre ...] $normal

<bam>   = bam table, tab-delimited, no header or header starting with Patient_ID (required for steps 0, 1, 4):
          col1 patient id, col2 sample name, col4 tissue type, col5 data type, col6 bam path
<rdir>  = full path of the folder holding files for this run (required); <name> is the folder name
          <rdir>/<patient>/                   bams, Mutect2 and readcount results of one patient
          <rdir>/<name>.mutect2.maf.rc        merged maf (somaticwrapper)
          <rdir>/<name>.mutect2.ch.*          CH mutation tables
          <rdir>/<name>.vaf.summary*.tsv      hotspot readcount (rcwrapper) and filtered hotspots
          <rdir>/<name>.mutect2.hotspot.merged.tsv   CH mutations (Mutect2) and filtered hotspots in one table
<log>   = full path of the folder for saving job scripts and LSF logs (default <rdir>.log)
<step>  = run a stage (required):
$green [0] Submit all steps with dependencies
$green [1] Set up run folder for Mutect2 (link bams as <rdir>/<patient>/<patient>.remDup.bam)
$green [2] Run somaticwrapper tumor-only pipeline (Mutect2 -> maf.rc)
$green [3] Filter the maf for CH genes, remove silent, add VAF
$cyan  [4] Set up run folder for hotspots (link bams as <patient>.N.bam, copy hotspot vcf as <patient>.rc.vcf)
$cyan  [5] Run rcwrapper (bam-readcount of CH hotspots)
$cyan  [6] Filter hotspot readcount summary by VAF and variant reads, and merge with the CH mutations of step 3$normal

Options:
<ref>         human reference fasta (required for steps 0, 2, 5)
<users>       compute1 username used in job group path (required)
<groupname>   job group name used as /<users>/<groupname> (required)
<q>           LSF queue (default general)
<sre>         force rerun for somaticwrapper: 1 yes / 0 no (default 0)
<swstep>      somaticwrapper step used by step 2 (default 0 = all with dependencies)
<mincov_t>    minimum coverage for filter_mutect2.pl (default 14)
<minvaf>      minimum VAF for filter_mutect2.pl (default 0.05)
<tnpat>       regex on tissue type (col4) to select bams (default 'Normal|Replacement|Cell pellet';
              bams ending in .N.bam are always selected)
<snpat>       regex on sample name (col2) to select bams (default: none), e.g. '-Ja|-JM|-Jm|-J1Jm'
<dtype>       regex on data type (col5) (default WXS)
<chgene>      CH gene list, one gene per line
<hotspot>     CH hotspot vcf (chr, start, end, ref, var)
<hotspotmaf>  CH hotspot maf with gene (col1) and protein change (col37), used to annotate the hotspots
              in the merged table of step 6 (none: no annotation)
<hs_minvaf>   minimum hotspot VAF in percent, exclusive (default 5)
<hs_minreads> minimum hotspot variant reads (default 2)
<swdir>       somaticwrapper folder; must be on branch <swbranch> (default tonly.v3.1)
<rcdir>       rcwrapper folder; must be on branch <rcbranch> (default v1.3)
              (set --swbranch/--rcbranch to none to skip the branch check)
<dry>         1: only print the commands of job submission / wrappers, do not run them (default 0)
OUT

# ---- CLI args ----
my $step_number      = -1;
my $f_bam_table      = '';
my $run_dir          = '';
my $log_dir          = '';
my $h38_REF          = '';
my $q_name           = 'general';
my $compute_username = '';
my $group_name       = '';
my $status_rerun     = 0;
my $sw_step          = 0;
my $mincov_t         = 14;
my $minvaf           = 0.05;
my $tn_pat           = 'Normal|Replacement|Cell pellet';
my $sn_pat           = '';
my $dtype_pat        = 'WXS';
my $f_chgene         = "/storage1/fs1/dinglab/Active/Projects/scao/ch/data/genelist19.nm04.tsv";
my $f_hotspot        = "/storage1/fs1/dinglab/Active/Projects/scao/ch/data/GP-77.unique.nc22.hotspot.vcf";
my $f_hotspot_maf    = "/storage1/fs1/dinglab/Active/Projects/scao/ch/data/GP-77.unique.nc22.hotspot.v3.maf";
my $hs_minvaf        = 5;
my $hs_minreads      = 2;
my $sw_dir           = "/storage1/fs1/songcao/Active/Git/somaticwrapper";
my $sw_branch        = "tonly.v3.1";
my $rc_dir           = "/storage1/fs1/songcao/Active/Git/rcwrapper";
my $rc_branch        = "v1.3";
my $dry              = 0;

GetOptions(
  "step=i"        => \$step_number,
  "bam=s"         => \$f_bam_table,
  "rdir=s"        => \$run_dir,
  "log=s"         => \$log_dir,
  "ref=s"         => \$h38_REF,
  "q=s"           => \$q_name,
  "users=s"       => \$compute_username,
  "groupname=s"   => \$group_name,
  "sre=i"         => \$status_rerun,
  "swstep=i"      => \$sw_step,
  "mincov_t=i"    => \$mincov_t,
  "minvaf=f"      => \$minvaf,
  "tnpat=s"       => \$tn_pat,
  "snpat=s"       => \$sn_pat,
  "dtype=s"       => \$dtype_pat,
  "chgene=s"      => \$f_chgene,
  "hotspot=s"     => \$f_hotspot,
  "hotspotmaf=s"  => \$f_hotspot_maf,
  "hs_minvaf=f"   => \$hs_minvaf,
  "hs_minreads=i" => \$hs_minreads,
  "swdir=s"       => \$sw_dir,
  "swbranch=s"    => \$sw_branch,
  "rcdir=s"       => \$rc_dir,
  "rcbranch=s"    => \$rc_branch,
  "dry=i"         => \$dry,
) or die $usage;

if ($run_dir eq "" || $step_number < 0 || $step_number > 6 ||
    $group_name eq "" || $compute_username eq "") {
  print "wrong option\n$usage";
  exit 1;
}

my %need_bam = map { $_ => 1 } (0, 1, 4);
my %need_ref = map { $_ => 1 } (0, 2, 5);
if ($need_bam{$step_number} && $f_bam_table eq "") { print "--bam is required for step $step_number\n$usage"; exit 1; }
if ($need_ref{$step_number} && $h38_REF eq "")     { print "--ref is required for step $step_number\n$usage"; exit 1; }
if ($need_bam{$step_number} && ! -s $f_bam_table)  { die "ERROR: bam table not found or empty: $f_bam_table\n"; }
if ($need_ref{$step_number} && ! -s $h38_REF)      { die "ERROR: reference not found: $h38_REF\n"; }

$run_dir =~ s/(.+)\/$/$1/;
my $run_name = (split(/\//, $run_dir))[-1];
if ($log_dir eq "") { $log_dir = "$run_dir.log"; }
$log_dir =~ s/(.+)\/$/$1/;
$sw_dir  =~ s/(.+)\/$/$1/;
$rc_dir  =~ s/(.+)\/$/$1/;

print "run dir=$run_dir\n";
print "run name=$run_name\n";
print "log dir=$log_dir\n";
print "step num=$step_number\n";
print "queue name=$q_name\n";
print "status rerun=$status_rerun\n";
print "dry run=$dry\n";

# ---- paths & dirs ----
# one run folder for both wrappers (same layout as a somaticwrapper run folder);
# the log folder must stay outside of it: every folder in <rdir> is taken as a sample
my $HOME1 = $log_dir;

my $job_files_dir = "$HOME1/tmpchscan";
my $lsf_file_dir  = "$HOME1/LSF_DIR_CHSCAN";

if (index("$log_dir/", "$run_dir/") == 0) { die "ERROR: --log must not be inside --rdir ($run_dir)\n"; }

foreach my $d ($run_dir, $job_files_dir, $lsf_file_dir) {
  if (! -d $d) { system("mkdir", "-p", $d) == 0 or die "ERROR: cannot create $d\n"; }
}

# script path prefix for helper scripts (perl); helpers live next to chscan.pl
# (\$PWD keeps the /storage1 path that is mounted in the docker jobs)
my $pwd = `echo \$PWD`; chomp $pwd;
my $script_dir = dirname($0);
if (!File::Spec->file_name_is_absolute($script_dir)) { $script_dir = File::Spec->canonpath("$pwd/$script_dir"); }
my $run_script_path = "/usr/bin/perl $script_dir/";

# inputs / outputs shared between steps
my $f_maf_rc     = "$run_dir/$run_name.mutect2.maf.rc";
my $ch_prefix    = "$run_dir/$run_name.mutect2.ch.with.header.rmsilent.maf";
my $f_vaf_sum    = "$run_dir/$run_name.vaf.summary.tsv";
my $f_vaf_filter = sprintf("%s/%s.vaf.summary.%.2f.r%d.tsv", $run_dir, $run_name, $hs_minvaf / 100, $hs_minreads);
my $f_merged     = "$run_dir/$run_name.mutect2.hotspot.merged.tsv";

# ---------------- SUBS ----------------

# make sure a wrapper repo is on the expected branch; job scripts call the
# helper scripts in that folder at run time, so the branch is not switched here
sub check_branch {
  my ($dir, $branch, $script) = @_;
  die "ERROR: $dir/$script not found\n" unless -e "$dir/$script";
  return if ($branch eq "" || $branch eq "none");
  my $cur = `git -C $dir rev-parse --abbrev-ref HEAD 2>/dev/null`; chomp $cur;
  if ($cur ne $branch) {
    die $red, "ERROR: $dir is on branch '$cur', expected '$branch'.\n",
        "Run: cd $dir; git checkout $branch   (make sure no queued jobs still need '$cur')", $normal, "\n";
  }
}

# read the bam table; returns ([patient id, bam], ...), one bam per patient
sub read_bam_table {
  my @samples = ();
  my %seen = ();
  open(my $IN, "<", $f_bam_table) or die "Cannot open $f_bam_table: $!\n";
  while (my $l = <$IN>) {
    chomp $l;
    $l =~ s/\r$//;
    next if ($l =~ /^Patient_ID/ || $l =~ /^\s*$/);
    my @t = split("\t", $l);
    next if @t < 6;
    my ($pid, $sn, $tn, $type, $f_bam) = @t[0, 1, 3, 4, 5];
    my $is_normal = ($tn =~ /$tn_pat/i || $f_bam =~ /\.N\.bam$/);
    next unless $is_normal;
    next unless $type =~ /$dtype_pat/;
    next unless ($sn_pat eq "" || $sn =~ /$sn_pat/);
    if (! -e $f_bam || ! -s $f_bam) { print $red, "WARNING: bam missing or empty, skipped: $f_bam\n", $normal; next; }
    if ($seen{$pid}) { print $red, "WARNING: more than one bam for $pid; using $seen{$pid}, ignoring $f_bam\n", $normal; next; }
    if ($pid =~ /\./) { print $red, "WARNING: patient id $pid contains '.', somaticwrapper will skip this folder\n", $normal; }
    $seen{$pid} = $f_bam;
    push @samples, [$pid, $f_bam];
  }
  close $IN;
  die "ERROR: no bam selected from $f_bam_table\n" unless @samples;
  return @samples;
}

# link bam + index into <dir>/<pid>/<pid>.<suffix>
sub link_bams {
  my ($dir_out, $suffix) = @_;
  my @pids = ();
  foreach my $s (read_bam_table()) {
    my ($pid, $f_bam) = @$s;
    my $dir_out_s = "$dir_out/$pid";
    if (! -d $dir_out_s) { system("mkdir", "-p", $dir_out_s) == 0 or die "ERROR: cannot create $dir_out_s\n"; }
    my $f_bam_out     = "$dir_out_s/$pid.$suffix";
    my $f_bam_out_bai = "$f_bam_out.bai";
    my $f_bam_bai     = "$f_bam.bai";
    if (! -e $f_bam_bai) { (my $alt = $f_bam) =~ s/\.bam$/.bai/; $f_bam_bai = $alt if -e $alt; }
    if (! -e $f_bam_out && ! -l $f_bam_out) { symlink($f_bam, $f_bam_out) or die "ERROR: cannot link $f_bam_out: $!\n"; }
    if (-e $f_bam_bai) {
      if (! -e $f_bam_out_bai && ! -l $f_bam_out_bai) { symlink($f_bam_bai, $f_bam_out_bai) or die "ERROR: cannot link $f_bam_out_bai: $!\n"; }
    }
    else { print $red, "WARNING: no bam index found for $f_bam\n", $normal; }
    print $dir_out_s, "\n";
    push @pids, $pid;
  }
  return @pids;
}

# run a wrapper (somaticwrapper / rcwrapper) from its own folder, echo its
# output, and return the job id of its run-level report job
sub run_wrapper {
  my ($dir, $cmd, $jid_tag) = @_;
  my $full = "cd $dir && $cmd";
  print $cyan, $full, $normal, "\n";
  return "" if $dry;
  my $jid = "";
  open(my $P, "-|", "$full 2>&1") or die "ERROR: cannot run $full: $!\n";
  while (my $l = <$P>) {
    print $l;
    if ($l =~ /Queued run-level job: $jid_tag=(\d+)/) { $jid = $1; }
  }
  close $P;
  die "ERROR: command failed (exit ".($? >> 8)."): $full\n" if $? != 0;
  return $jid;
}

sub submit_job {
  my ($current_job_file, @dep_jids) = @_;   # the job waits for all job ids given
  my $lsf_out = "$lsf_file_dir/$current_job_file.out";
  my $lsf_err = "$lsf_file_dir/$current_job_file.err";
  @dep_jids = grep { defined $_ && $_ ne "" } @dep_jids;
  my $dep = @dep_jids ? "-w \"".join(" && ", map { "done($_)" } @dep_jids)."\" " : "";
  my $cmd = "LSF_DOCKER_PRESERVE_ENVIRONMENT=false bsub ${dep}-q $q_name -g /$compute_username/$group_name -n 1 -R \"select[mem>4000] rusage[mem=4000]\" -M 4000000 -a 'docker(scao/dailybox)' -o $lsf_out -e $lsf_err bash $job_files_dir/$current_job_file";
  if ($dry) { print $cyan, $cmd, $normal, "\n"; return ""; }
  `rm -f $lsf_out $lsf_err`;
  my $out = `$cmd`;
  print $out;
  return ($out =~ /Job <(\d+)>/) ? $1 : "";
}

# step 1
sub setup_tonly {
  print $yellow, "\nSetting up run folder $run_dir for Mutect2 ...", $normal, "\n";
  my @pids = link_bams($run_dir, "remDup.bam");
  print scalar(@pids), " samples linked in $run_dir\n";
}

# step 2
sub run_somaticwrapper {
  my ($sw_step_used) = @_;
  check_branch($sw_dir, $sw_branch, "somaticwrapper.pl");
  print $yellow, "\nRunning somaticwrapper (step $sw_step_used) on $run_dir ...", $normal, "\n";
  my $cmd = "perl somaticwrapper.pl --rdir $run_dir --log $log_dir --ref $h38_REF --q $q_name --users $compute_username --groupname $group_name --sre $status_rerun --mincov_t $mincov_t --minvaf $minvaf --step $sw_step_used";
  $SW_J5_JID = run_wrapper($sw_dir, $cmd, "j5");
  print "somaticwrapper run-level job: j5=$SW_J5_JID\n";
}

# step 3
sub bsub_ch_maf {
  my ($status_dep) = @_;
  my $current_job_file = "j3_ch_maf_${run_name}.sh";

  open(my $FH, ">", "$job_files_dir/$current_job_file") or die $!;
  print $FH "#!/bin/bash\n";
  print $FH "if [ ! -s \"$f_maf_rc\" ]; then echo \"ERROR: missing maf: $f_maf_rc\" >&2; exit 1; fi\n";
  print $FH "    ".$run_script_path."ch_maf_filter.pl $f_maf_rc $f_chgene $ch_prefix\n";
  close $FH;

  my $dep = "";
  if (defined $status_dep && $status_dep eq "1") {
    die "ERROR: no job id for the somaticwrapper report job; run step 3 after $f_maf_rc is made\n" unless ($SW_J5_JID || $dry);
    $dep = $SW_J5_JID;
  }
  $J3_JID = submit_job($current_job_file, $dep);
}

# step 4
sub setup_hotspot {
  print $yellow, "\nSetting up run folder $run_dir for hotspot readcount ...", $normal, "\n";
  die "ERROR: hotspot vcf not found: $f_hotspot\n" unless -s $f_hotspot;
  my @pids = link_bams($run_dir, "N.bam");
  foreach my $pid (@pids) {
    system("cp", $f_hotspot, "$run_dir/$pid/$pid.rc.vcf") == 0 or die "ERROR: cannot copy $f_hotspot to $run_dir/$pid\n";
  }
  print scalar(@pids), " samples linked in $run_dir\n";
}

# step 5
sub run_rcwrapper {
  check_branch($rc_dir, $rc_branch, "rcwrapper.pl");
  print $yellow, "\nRunning rcwrapper on $run_dir ...", $normal, "\n";
  my $cmd = "perl rcwrapper.pl --rdir $run_dir --log $log_dir --ref $h38_REF --users $compute_username --groupname $group_name --q $q_name --step 0";
  $RC_J2_JID = run_wrapper($rc_dir, $cmd, "j2");
  print "rcwrapper run-level job: j2=$RC_J2_JID\n";
}

# step 6
sub bsub_hotspot_filter {
  my ($status_dep) = @_;
  my $current_job_file = "j6_hotspot_filter_${run_name}.sh";

  open(my $FH, ">", "$job_files_dir/$current_job_file") or die $!;
  print $FH "#!/bin/bash\n";
  print $FH "if [ ! -s \"$f_vaf_sum\" ]; then echo \"ERROR: missing readcount summary: $f_vaf_sum\" >&2; exit 1; fi\n";
  print $FH "    ".$run_script_path."hotspot_vaf_filter.pl $f_vaf_sum $f_vaf_filter $hs_minvaf $hs_minreads || exit 1\n";
  # merge with the CH mutations of step 3
  print $FH "if [ ! -s \"$ch_prefix.cut.vaf.tsv\" ]; then echo \"ERROR: missing CH mutation table (run step 3 first), no merged table: $ch_prefix.cut.vaf.tsv\" >&2; exit 1; fi\n";
  my $hsmaf = ($f_hotspot_maf eq "" || $f_hotspot_maf eq "none") ? "" : " $f_hotspot_maf";
  if ($hsmaf ne "" && ! -s $f_hotspot_maf) { die "ERROR: hotspot maf not found: $f_hotspot_maf (use --hotspotmaf none to merge without annotation)\n"; }
  print $FH "    ".$run_script_path."ch_merge.pl $ch_prefix.cut.vaf.tsv $f_vaf_filter $f_merged$hsmaf || exit 1\n";
  close $FH;

  my @dep = ();
  if (defined $status_dep && $status_dep eq "1") {
    die "ERROR: no job id for the rcwrapper report job; run step 6 after $f_vaf_sum is made\n" unless ($RC_J2_JID || $dry);
    die "ERROR: no job id for the CH maf filter job; run step 6 after $ch_prefix.cut.vaf.tsv is made\n" unless ($J3_JID || $dry);
    @dep = ($RC_J2_JID, $J3_JID);
  }
  $J6_JID = submit_job($current_job_file, @dep);
}

# ---------------- MAIN ----------------

if ($step_number == 0) {
  # check both wrappers before anything is submitted
  check_branch($sw_dir, $sw_branch, "somaticwrapper.pl");
  check_branch($rc_dir, $rc_branch, "rcwrapper.pl");

  setup_tonly();                 # 1
  run_somaticwrapper(0);         # 2: j1 -> j2 -> j3 -> j4 -> j5
  bsub_ch_maf(1);                # 3 waits on somaticwrapper j5
  setup_hotspot();               # 4
  run_rcwrapper();               # 5: j0 -> j1 -> j2
  bsub_hotspot_filter(1);        # 6 waits on rcwrapper j2 and on the CH maf filter (3)
  print "Queued CH jobs: maf filter=$J3_JID hotspot filter=$J6_JID\n";
}
elsif ($step_number == 1) { setup_tonly(); }
elsif ($step_number == 2) { run_somaticwrapper($sw_step); }
elsif ($step_number == 3) {
  print $yellow, "Submitting job for CH gene filtering of $f_maf_rc ...", $normal, "\n";
  bsub_ch_maf(0);
}
elsif ($step_number == 4) { setup_hotspot(); }
elsif ($step_number == 5) { run_rcwrapper(); }
elsif ($step_number == 6) {
  print $yellow, "Submitting job for filtering hotspot readcount $f_vaf_sum and merging with the CH mutations ...", $normal, "\n";
  bsub_hotspot_filter(0);
}

if ($step_number == 0 || $step_number == 3) {
  print "CH mutations: $ch_prefix.cut.vaf.tsv\n";
}
if ($step_number == 0 || $step_number == 6) {
  print "CH hotspots:  $f_vaf_filter\n";
  print "Merged table: $f_merged\n";
}

exit 0;
