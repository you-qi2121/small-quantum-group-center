import sys
if len(sys.argv)>1 and sys.argv[1] in ("verify-certificate", "verify-flag"):
    if len(sys.argv)!=2: raise SystemExit("verify-certificate accepts no extra arguments")
    from packages.sl8.verify_certificate import verify
    verify()
else:
    from packages.common.cli import main
    main(8)
