"""Non-targeted mzML -> XCMS local features -> current MS2 engine -> XLSX."""
import argparse
import logging
from pathlib import Path

from .untargeted import UntargetedConfig, XCMS_CENTERS, run_untargeted


def main(argv=None):
    parser=argparse.ArgumentParser(description='SphinGOlipID non-targeted XCMS mzML workflow')
    parser.add_argument('mzml',nargs='+',type=Path)
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--polarity',choices=('+','-'),default='+')
    precursor=parser.add_mutually_exclusive_group()
    precursor.add_argument('--precursor-ppm',type=float)
    precursor.add_argument('--precursor-da',type=float)
    parser.add_argument('--xcms-roi-ppm',type=float)
    parser.add_argument('--xcms-prefilter-scans',type=int,default=3)
    parser.add_argument('--xcms-prefilter-intensity',type=float)
    parser.add_argument('--xcms-mzdiff',type=float,default=-.001)
    parser.add_argument('--xcms-mz-center-fun',choices=XCMS_CENTERS,default='wMean')
    parser.add_argument('--xcms-integrate',type=int,choices=(1,2),default=1)
    parser.add_argument('--xcms-fitgauss',action='store_true')
    tolerance=parser.add_mutually_exclusive_group()
    tolerance.add_argument('--fragment-ppm',type=float)
    tolerance.add_argument('--fragment-da',type=float)
    parser.add_argument('--min-total-score','--min-score',type=float,default=50.,help='Current MS2 total score threshold (0–100).')
    parser.add_argument('--top-n',type=int,default=1)
    parser.add_argument('--peakwidth-min',type=float,default=5.,help='seconds')
    parser.add_argument('--peakwidth-max',type=float,default=60.,help='seconds')
    parser.add_argument('--noise',type=float,default=1000.)
    parser.add_argument('--snthresh',type=float,default=3.)
    parser.add_argument('--rscript',type=Path)
    parser.add_argument('--save-intermediate',action='store_true')
    args=parser.parse_args(argv)
    if args.precursor_ppm is None and args.precursor_da is None:
        args.precursor_ppm = 10.
    try:
        config=UntargetedConfig(tuple(args.mzml),args.output,polarity=args.polarity,
            precursor_ppm=args.precursor_ppm,precursor_da=args.precursor_da,
            **{k:v for k,v in vars(args).items() if k.startswith('xcms_')},
            fragment_ppm=None if args.fragment_da is not None else args.fragment_ppm if args.fragment_ppm is not None else 20.,
            fragment_da=args.fragment_da,min_total_score=args.min_total_score,top_n=args.top_n,
            peakwidth_min=args.peakwidth_min,peakwidth_max=args.peakwidth_max,
            noise=args.noise,snthresh=args.snthresh,rscript_path=args.rscript,save_intermediate=args.save_intermediate)
    except ValueError as exc:
        parser.error(str(exc))
    logger=logging.getLogger('sphingolipid_toolkit.untargeted')
    logger.setLevel(logging.INFO)
    handler=logging.StreamHandler()
    logger.addHandler(handler)
    try:
        run_untargeted(config,logger)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    finally:
        logger.removeHandler(handler)
        handler.close()
    return 0


if __name__=='__main__':raise SystemExit(main())
