Three test files read the tutorial, the workflows and the type stub from the checkout, so they also pass in the wheel jobs.
Each pull request that starts the Python jobs now runs the Python tests once from a copy of the folder that the wheel jobs use.
