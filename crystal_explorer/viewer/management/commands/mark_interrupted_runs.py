from django.core.management.base import BaseCommand
from django.utils import timezone

from viewer.models import SearchRun


class Command(BaseCommand):
    help = ("Mark searches left 'running' by a server restart as failed. "
            "Run at startup, before the web server starts, so no search "
            "thread can still be alive.")

    def handle(self, *args, **options):
        count = SearchRun.objects.filter(status=SearchRun.STATUS_RUNNING).update(
            status=SearchRun.STATUS_FAILED,
            error_message="Interrupted by a server restart. Please run the search again.",
            progress_label="",
            finished_at=timezone.now(),
        )
        self.stdout.write(f"Marked {count} interrupted search(es) as failed.")
