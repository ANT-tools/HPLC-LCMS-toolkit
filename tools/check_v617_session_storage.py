"""Read-only audit of a v6.1.7 session's shared data cache.

Run while the toolkit is closed:
    python tools/check_v617_session_storage.py "D:\\data\\Gly1.hplcms"
Use --clean-unused ONLY after backing up and closing all toolkit windows.
"""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from lcms_toolkit.session.maintenance import inspect_assets


def human(n):
    for suffix in ('B','KiB','MiB','GiB','TiB'):
        if n<1024:return f'{n:.1f} {suffix}'
        n/=1024
    return f'{n:.1f} PiB'

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('session',type=Path)
p.add_argument('--clean-unused',action='store_true')
a=p.parse_args()
s=inspect_assets(a.session,delete_unused=a.clean_unused)
print('Shared asset folder:',s['directory'])
print('Sessions using it:',', '.join(s['linked_sessions']))
print('Data assets:',s['asset_count'],'| disk use:',human(s['total_bytes']))
print('Potentially reclaimable:',human(s['reclaimable_bytes']))
if a.clean_unused:print('Removed unused assets:',s['removed_count'])
else:print('Dry-run only. No files were deleted.')
