# Developer shortcuts. Not part of the built package (.Rbuildignore).

.PHONY: clean

# Remove compiled objects from src/. Objects left by an earlier build can be
# linked against newer headers and crash at run time.
clean:
	rm -f src/*.o src/*.so src/*.dll
