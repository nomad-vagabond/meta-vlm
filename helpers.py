import time
import random
import functools
import logging

import requests

from splinecloud_scipy import load_subset, load_spline, load_spline_surface

logger = logging.getLogger(__name__)

RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}


def retry_on_failure(max_retries=4, base_delay=1.0, max_delay=20.0, 
                     backoff_factor=2.0, jitter=0.3):
    """
    Decorator that retries a function on network errors, timeouts,
    or retryable HTTP status codes, using exponential backoff with jitter.
    """
    def decorator(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            delay = base_delay
            last_exc = None

            for attempt in range(1, max_retries + 1):
                try:
                    return func(*args, **kwargs)

                except requests.exceptions.HTTPError as exc:
                    status = exc.response.status_code if exc.response is not None else None
                    if status not in RETRYABLE_STATUS_CODES:
                        raise  # don't retry on 4xx client errors like 404/401
                    last_exc = exc

                except (requests.exceptions.Timeout,
                        requests.exceptions.ConnectionError) as exc:
                    last_exc = exc

                if attempt == max_retries:
                    break

                sleep_time = min(delay, max_delay) + random.uniform(0, jitter * delay)
                logger.info(
                    "The server refuses connection. Retrying... (%d/%d, waiting %.1fs)",
                    attempt, max_retries, sleep_time
                )
                time.sleep(sleep_time)
                delay *= backoff_factor

            raise last_exc

        return wrapper
    return decorator

