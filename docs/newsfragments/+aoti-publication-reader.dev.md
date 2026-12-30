`AotiPublicationTest` and its stress test no longer fail when their reader starts late.
On a busy machine the writers could finish before the first read, and the test counted that as a failure.
Each writer now waits for the first read before it publishes its last file.
