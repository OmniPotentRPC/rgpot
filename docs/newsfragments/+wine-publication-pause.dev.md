`AotiPublicationTest` pauses between two reads under Wine, which cannot replace a file that is open. Without the pause its reader could keep a writer out until the deadline.
