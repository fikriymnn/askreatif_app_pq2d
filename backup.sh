#!/usr/bin/env bash
# Cadangan database ke backups/, simpan 14 terakhir. Dipakai deploy.sh dan cron.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
umask 077
mkdir -p backups
file="backups/askreatif-$(date +%Y%m%d-%H%M%S).dump"
docker compose -f docker-compose.prod.yml exec -T db pg_dump -U askreatif -Fc askreatif > "$file.tmp" < /dev/null
mv "$file.tmp" "$file"
ls -1t backups/askreatif-*.dump | tail -n +15 | xargs -r rm -f
echo "Cadangan: $file"
