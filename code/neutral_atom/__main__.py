import argparse
from pathlib import Path
from .plot import render
from .runner import execute


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ["demo","validate"]:
        sub = commands.add_parser(name)
        default = "baseline" if name == "demo" else "validation"
        sub.add_argument("--config",type=Path,default=Path(f"configs/{default}.json"))
        sub.add_argument("--out",type=Path,required=True)
    commands.add_parser("plot").add_argument("--run",type=Path,required=True)
    args = parser.parse_args()
    if args.command == "plot":
        render(args.run)
    else:
        report = execute(args.config,args.out,args.command=="validate")
        print(report["status"], args.out)


if __name__ == "__main__":
    main()
