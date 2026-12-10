#!/usr/bin/env bash
# Check that Postgres accepts the password in .env (make up, once db is running).
#
# Postgres reads POSTGRES_PASSWORD only when its volume is first created; afterwards it
# keeps that password. If .env is lost or recreated while the volume survives (a fresh
# clone, a deleted .env: scripts/env-secrets.sh then generates a new random password),
# the two disagree and web exits with "password authentication failed" deep in a
# traceback. This says so plainly, before web starts, with both ways out.
#
# The check connects from inside the db container by its service name, not localhost:
# the image trusts loopback connections without a password, so only a connection over
# the network tests the password the way web's does.
set -euo pipefail

out=$(docker compose exec -T db sh -c \
  'PGPASSWORD="$POSTGRES_PASSWORD" psql -h db -U "$POSTGRES_USER" -d "$POSTGRES_DB" -tAc "select 1"' 2>&1) \
  && exit 0

if ! grep -q "password authentication failed" <<<"$out"; then
  echo "Could not check the database password:" >&2
  echo "$out" >&2
  exit 1
fi

cat >&2 <<'EOF'

The database refused the password in .env (POSTGRES_PASSWORD).

Postgres keeps the password it was first set up with, and .env now holds a different
one. This happens when .env is deleted or recreated (for example by a fresh clone)
while Docker's data volumes from an earlier install remain.

Fix it in one of two ways:

  1. Keep your jobs and data: set the database's password to the one in .env, then
     run make up again.

       docker compose exec db sh -c 'psql -U "$POSTGRES_USER" -d "$POSTGRES_DB" -c "ALTER USER $POSTGRES_USER PASSWORD '"'"'$POSTGRES_PASSWORD'"'"'"'
       make up

     (Or, if you still have the old .env, put its POSTGRES_PASSWORD back.)

  2. Start over: delete the data volumes. This DELETES EVERY JOB, alignment and
     result file this PhyloBot holds, and cannot be undone.

       docker compose down -v
       make up

EOF
exit 1
