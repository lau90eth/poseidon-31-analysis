FROM ubuntu:24.04
RUN apt-get update && apt-get install -y python3 python3-sympy singular git
WORKDIR /work
COPY . .
CMD ["python3", "poseidon_prize_v5.py"]
