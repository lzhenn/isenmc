"""M1 data interface commands."""
import argparse
import json
from . import __version__
from .inspection import inspect

def main(argv=None):
    parser=argparse.ArgumentParser(description="M1 single-day data validation")
    parser.add_argument('--version',action='version',version=__version__)
    sub=parser.add_subparsers(dest='command',required=True)
    for name,helptext in [('check','Read and inspect a single day'),('prepare','Export standardised 1-degree input fields')]:
        p=sub.add_parser(name,help=helptext);p.add_argument('config')
    args=parser.parse_args(argv)
    report=inspect(args.config,write_standardized=args.command=='prepare')
    print(json.dumps(report,ensure_ascii=False,indent=2))
    return 0
if __name__=='__main__':raise SystemExit(main())
