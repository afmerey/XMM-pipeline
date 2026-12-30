import os, sys, tarfile, subprocess, logging, re, time, shutil
from glob import glob

# --- CORE UTILITIES ---

def run_sas(cmd, desc, log):
    # Executes a SAS command and captures output in a log file.
    logging.info(f"Running: {desc}...")
    try:
        with open(log, "a") as f:
            subprocess.run(cmd, shell=True, check=True, stdout=f, stderr=f)
        return True
    except subprocess.CalledProcessError:
        logging.error(f"FAILED: {desc}. Check the log for details.")
        return False

def check_env():
    # Verifies local calibration index and summary files exist.
    if not (glob("ccf.cif") and glob("*SUM.SAS")):
        print("ERROR: Local calibration (ccf.cif) or summary (*SUM.SAS) not found.")
        sys.exit(1)
    os.environ['SAS_CCF'] = os.path.abspath("ccf.cif")
    os.environ['SAS_ODF'] = os.path.abspath(glob("*SUM.SAS")[0])

# --- MODULAR TASKS ---

def task_pileup(log):
    # Generates epatplot to check for pile-up using existing regions.
    print("\n--- PILE-UP CHECK (epatplot) ---")
    for cfits in glob("*_clean.fits"):
        if "oot" in cfits: continue
        cam = cfits.replace('_clean.fits', '')
        src_reg = f"src_{cam}.reg"
        
        if not os.path.exists(src_reg):
            print(f"SKIP: {src_reg} not found. Run spectra task first.")
            continue

        s_co = parse_region(src_reg)
        out_ps = f"{cam}_epatplot.ps"
        temp_ev = f"{cam}_temp_epat.fits"
        
        expr = f"(X,Y) IN {s_co}" if not any(op in s_co for op in ['&&', '||']) else s_co
        run_sas(f"evselect table={cfits}:EVENTS withfilteredset=yes filteredset={temp_ev} expression='{expr}'", f"Preparing epatplot {cam}", log)
        run_sas(f"epatplot set={temp_ev} plotfile={out_ps} useplotfile=yes", f"Running epatplot {cam}", log)
        if os.path.exists(temp_ev): os.remove(temp_ev)

def task_gti(log, emin=None, emax=None, method=None):
    # Performs GTI filtering for solar flare reduction.
    print("\n--- GTI FILTERING ---")
    if emin is None or emax is None:
        emin = input("   - Enter Minimum Energy (eV) [300]: ") or "300"
        emax = input("   - Enter Maximum Energy (eV) [10000]: ") or "10000"
    if method is None:
        method = input("   - Filtering Method ('espfilt' or 'standard') [espfilt]: ") or "espfilt"
    
    for cal in glob("*_cal.fits"):
        cam_prefix = cal.replace('_cal.fits', '')
        cam_tokens = cam_prefix.split('_') 
        inst, expid = cam_tokens[0].lower(), cam_tokens[1]
        gti_file = f"{cam_prefix}_gti.fits"
        
        if method.lower() == "espfilt":
            run_sas(f"espfilt eventfile={cal} method=histogram", f"espfilt {cam_prefix}", log)
            gti_list = glob(f"{inst}{expid}*-gti.fits")
            if not gti_list: continue
            gti_file = gti_list[0]
        else:
            lc_fits = f"{cam_prefix}_high_lc.fits"
            run_sas(f"evselect table={cal} withrateset=Y rateset={lc_fits} maketimecolumn=Y timebinsize=100 makeratecolumn=Y expression='PI in [10000:12000]'", f"High-E LC {cam_prefix}", log)
            print(f"\n>>> Launching plot for {cam_prefix}...")
            subprocess.Popen(f"dsplot table={lc_fits} x=TIME y=RATE > /dev/null 2>&1", shell=True)
            time.sleep(2) 
            print(f"\nACTION: Inspect the {cam_prefix} lightcurve window.")
            limit = ""
            while not limit:
                limit = input(f"\n   - Enter Count Rate Threshold for {cam_prefix} (e.g., 0.4): ").strip()
            run_sas(f"tabgtigen table={lc_fits} gtiset={gti_file} expression='RATE<{limit}'", f"Manual GTI {cam_prefix}", log)
        
        pat, flg = (4, "#XMMEA_EP") if "PN" in cal else (12, "#XMMEA_EM")
        out = f"{cam_prefix}_clean.fits"
        expr = f"(PATTERN<={pat}) && (PI in [{emin}:{emax}]) && {flg} && (GTI({gti_file},TIME)) && (FLAG==0)"
        run_sas(f"evselect table={cal}:EVENTS withfilteredset=yes filteredset={out} expression='{expr}'", f"Filtering {cam_prefix}", log)

        if "PN" in cam_prefix and os.path.exists(f"{cam_prefix}_oot_cal.fits"):
            run_sas(f"evselect table={cam_prefix}_oot_cal.fits:EVENTS withfilteredset=yes filteredset={cam_prefix}_oot_clean.fits expression='{expr}'", f"Filtering OOT {cam_prefix}", log)

def parse_region(reg_path):
    # Parses DS9 region files, wrapping shapes in (X,Y) IN and preserving operators like && and &&!.
    with open(reg_path, 'r') as f:
        lines = f.read().splitlines()
    
    tokens = []
    shape_pattern = re.compile(r'^(circle|annulus|box|ellipse|polygon)\(.*\)', re.IGNORECASE)
    
    for line in lines:
        line = line.strip()
        if not line or line.startswith('#') or line.startswith('global') or line in ['fk5', 'icrs', 'galactic', 'ecliptic', 'physical', 'image', 'detector']:
            continue
        if '#' in line:
            line = line.split('#')[0].strip()
        if not line:
            continue
        
        # Split line into parts to handle inline operators (e.g., &&, &&!, ||) and shapes
        parts = re.split(r'(\&\&!?|\|\|)', line)
        for part in parts:
            part = part.strip()
            if not part:
                continue
            if part in ['&&', '&&!', '||']:
                tokens.append(part)
            elif shape_pattern.match(part):
                tokens.append(f"((X,Y) IN {part})")
            else:
                tokens.append(part)
                
    return " ".join(tokens)

def task_spectra(work_dir, log, emin=None, emax=None, bin_val=None):
    # Extracts spectra and performs dual-stage grouping (SAS + HEASOFT).
    print("\n--- SPECTRA EXTRACTION ---")
    if emin is None or emax is None:
        emin = input("   - Enter Minimum Energy (eV) [300]: ") or "300"
        emax = input("   - Enter Maximum Energy (eV) [10000]: ") or "10000"
    if bin_val is None:
        bin_val = input("   - Enter Binning Method ('optimum' or integer [25]) [optimum]: ") or "optimum"
    
    for cfits in glob("*_clean.fits"):
        if "oot" in cfits: continue
        cam = cfits.replace('_clean.fits', '')
        abs_cfits = os.path.abspath(cfits)
        img = f"{cam}_img.fits"
        src_reg, bkg_reg = f"src_{cam}.reg", f"bkg_{cam}.reg"
        
        run_sas(f"evselect table={cfits}:EVENTS withimageset=yes imageset={img} xcolumn=X ycolumn=Y ximagebinsize=80 yimagebinsize=80", f"Image {cam}", log)
        
        if not (os.path.exists(src_reg) and os.path.exists(bkg_reg)):
            print(f"ACTION: Define {src_reg} and {bkg_reg} in DS9.")
            ds9_cmd = f"env -u LD_LIBRARY_PATH -u PYTHONPATH -u TCL_LIBRARY -u TK_LIBRARY ds9 {img} -zoom to fit"
            subprocess.Popen(ds9_cmd, shell=True)
            while not (os.path.exists(src_reg) and os.path.exists(bkg_reg)): time.sleep(2)

        s_co = parse_region(src_reg)
        b_co = parse_region(bkg_reg)
        
        s_dir = os.path.join(work_dir, "Spectra")
        if not os.path.exists(s_dir): os.makedirs(s_dir)
        c_max, pat = (20479, 4) if "PN" in cam else (11999, 12)

        for lbl, co in [("src", s_co), ("bkg", b_co)]:
            pi = os.path.join(s_dir, f"{cam}_{lbl}.pi")
            expr = f"(FLAG==0) && (PATTERN<={pat}) && ({co})"
            run_sas(f"evselect table={abs_cfits}:EVENTS withspectrumset=yes spectrumset={pi} energycolumn=PI spectralbinsize=5 withspecranges=yes specchannelmin=0 specchannelmax={c_max} expression='{expr}'", f"Spec {cam} {lbl}", log)
            run_sas(f"backscale spectrumset={pi} badpixlocation={abs_cfits}", f"Backscale {cam}", log)

        oot_clean = f"{cam}_oot_clean.fits"
        if os.path.exists(oot_clean):
            oot_pi = os.path.join(s_dir, f"{cam}_oot.pi")
            run_sas(f"evselect table={os.path.abspath(oot_clean)}:EVENTS withspectrumset=yes spectrumset={oot_pi} energycolumn=PI spectralbinsize=5 withspecranges=yes specchannelmin=0 specchannelmax={c_max} expression='(FLAG==0) && (PATTERN<={pat}) && ({s_co})'", f"Spec OOT {cam}", log)

        os.chdir(s_dir)
        run_sas(f"rmfgen spectrumset={cam}_src.pi rmfset={cam}.rmf", f"RMF {cam}", log)
        run_sas(f"arfgen spectrumset={cam}_src.pi arfset={cam}.arf withrmfset=yes rmfset={cam}.rmf badpixlocation={abs_cfits}", f"ARF {cam}", log)
        
        # LINKING ORIGINAL BACKGROUND (OOT stays separate in folder)
        final_bkg = f"{cam}_bkg.pi"

        if bin_val.lower() == "optimum":
            run_sas(f"specgroup spectrumset={cam}_src.pi backgndset={final_bkg} rmfset={cam}.rmf arfset={cam}.arf groupedset={cam}_temp.pi mincounts=1", f"Linking {cam}", log)
            run_sas(f"ftgrouppha infile={cam}_temp.pi outfile={cam}_grp.pi grouptype=optimum respfile={cam}.rmf clobber=yes", f"HEASOFT Optimum {cam}", log)
            if os.path.exists(f"{cam}_temp.pi"): os.remove(f"{cam}_temp.pi")
        else:
            run_sas(f"specgroup spectrumset={cam}_src.pi backgndset={final_bkg} rmfset={cam}.rmf arfset={cam}.arf groupedset={cam}_grp.pi mincounts={bin_val} oversample=3", f"SAS specgroup {cam}", log)
        
        os.chdir(work_dir)

def task_lc(work_dir, log):
    # Extracts and corrects lightcurves.
    print("\n--- LIGHTCURVE EXTRACTION ---")
    l_dir = os.path.join(work_dir, "Lightcurves")
    if not os.path.exists(l_dir): os.makedirs(l_dir)
    
    for cfits in glob("*_clean.fits"):
        if "oot" in cfits: continue
        cam = cfits.replace('_clean.fits', '')
        if not (os.path.exists(f"src_{cam}.reg") and os.path.exists(f"bkg_{cam}.reg")): continue

        s_co = parse_region(f"src_{cam}.reg")
        b_co = parse_region(f"bkg_{cam}.reg")
        s_lc, b_lc = os.path.join(l_dir, f"{cam}_s.lc"), os.path.join(l_dir, f"{cam}_b.lc")
        
        for lc_out, co in [(s_lc, s_co), (b_lc, b_co)]:
            expr = f"(FLAG==0) && (PATTERN<={4 if 'PN' in cam else 12}) && ({co}) && (PI in [200:10000])"
            run_sas(f"evselect table={os.path.abspath(cfits)}:EVENTS energycolumn=PI withrateset=yes rateset={lc_out} timebinsize=100 maketimecolumn=yes makeratecolumn=yes expression='{expr}'", f"LC {cam}", log)
        run_sas(f"epiclccorr srctslist={s_lc} eventlist={os.path.abspath(cfits)} bkgtslist={b_lc} withbkgset=yes applyabsolutecorrections=yes outset={os.path.join(l_dir, f'{cam}_corr.lc')}", f"LC Corr {cam}", log)

# --- MAIN ---

def main():
    if not shutil.which("cifbuild"):
        print("ERROR: SAS is not initialized."); sys.exit(1)

    if len(sys.argv) > 1:
        arg = sys.argv[1].lower()
        check_env()
        log = os.path.abspath("pipeline.log")
        logging.basicConfig(level=logging.INFO, format='%(message)s', handlers=[logging.FileHandler(log), logging.StreamHandler(sys.stdout)])
        
        if arg == "gti": task_gti(log)
        elif arg == "spectra": task_spectra(os.getcwd(), log)
        elif arg == "lc": task_lc(os.getcwd(), log)
        elif arg == "pileup": task_pileup(log)
        sys.exit(0)

    print("\n--- XTRON PIPELINE v5.0 ---")
    tar_name = input("1. Enter ODF tar file (e.g. 0804670601.tar.gz): ").strip()
    emin = input("2. Min Energy (eV) [300]: ") or "300"
    emax = input("3. Max Energy (eV) [10000]: ") or "10000"
    f_method = input("4. Filtering Method ('espfilt' or 'standard') [espfilt]: ") or "espfilt"
    bin_val = input("5. Binning Method ('optimum' or integer [25]) [optimum]: ") or "optimum"
    do_oot = input("6. Process PN OOT events? (y/n) [n]: ").lower() == 'y'

    obs_id = re.search(r'\d{10}', tar_name).group(0) if re.search(r'\d{10}', tar_name) else "Obs"
    work_dir = os.path.abspath(f"XTron_{obs_id}")
    if not os.path.exists(work_dir): os.makedirs(work_dir)
    os.chdir(work_dir)
    log = os.path.join(work_dir, "pipeline.log")
    logging.basicConfig(level=logging.INFO, format='%(message)s', handlers=[logging.StreamHandler(sys.stdout), logging.FileHandler(log)])

    odf_path = os.path.join(work_dir, "ODF")
    if not os.path.exists(odf_path): os.makedirs(odf_path)
    with tarfile.open(os.path.join("..", tar_name), 'r') as t: t.extractall(odf_path)
    for nested in glob(os.path.join(odf_path, "*.TAR")):
        with tarfile.open(nested, 'r') as t: t.extractall(odf_path); os.remove(nested)

    os.environ['SAS_ODF'] = odf_path
    run_sas("cifbuild fullpath=yes", "CCF", log)
    os.environ['SAS_CCF'] = os.path.abspath("ccf.cif")
    run_sas(f"odfingest odfdir={odf_path} outdir={work_dir}", "Summary", log)
    os.environ['SAS_ODF'] = os.path.abspath(glob("*SUM.SAS")[0])

    run_sas("epproc", "PN-proc", log)
    run_sas("emproc", "MOS-proc", log)
    
    if do_oot:
        oot_tmp = os.path.join(work_dir, "OOT_TMP")
        if not os.path.exists(oot_tmp): os.makedirs(oot_tmp)
        os.chdir(oot_tmp)
        run_sas("epproc withoutoftime=yes", "PN-OOT-proc-isolated", log)
        oot_raw = glob("*ImagingEvts.ds")
        if oot_raw:
            m = re.search(r'E(PN)_([SU]\d{3})', oot_raw[0])
            if m: shutil.move(oot_raw[0], os.path.join(work_dir, f"{m.group(1)}_{m.group(2)}_oot_cal.fits"))
        os.chdir(work_dir)
        shutil.rmtree(oot_tmp)

    for f in glob("*ImagingEvts.ds"):
        m = re.search(r'E(PN|MOS1|MOS2)_([SU]\d{3})', f)
        if m: os.rename(f, f"{m.group(1)}_{m.group(2)}_cal.fits")

    task_gti(log, emin=emin, emax=emax, method=f_method)
    task_spectra(work_dir, log, emin=emin, emax=emax, bin_val=bin_val)
    task_pileup(log)
    task_lc(work_dir, log)

    print("\n" + "="*30 + "\n PIPELINE COMPLETE \n Products in: " + work_dir + "\n" + "="*30 + "\n")
    
if __name__ == "__main__":
    main()
