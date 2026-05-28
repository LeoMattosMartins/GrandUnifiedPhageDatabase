from datetime import datetime
from sqlalchemy import Column, Integer, String, Float, DateTime, ForeignKey, CheckConstraint, Enum, JSON
from sqlalchemy.orm import declarative_base, relationship
from sqlalchemy.sql import func

Base = declarative_base()

class Host(Base):
    __tablename__ = 'hosts'
    
    host_taxid = Column(Integer, primary_key=True)
    genus = Column(String(100), nullable=False)
    species = Column(String(100), nullable=False)
    strain = Column(String(150))
    updated_at = Column(DateTime, server_default=func.now(), onupdate=func.now())
    
    phages = relationship("Phage", back_populates="host")


class Phage(Base):
    __tablename__ = 'phages'
    
    upd_id = Column(Integer, primary_key=True, autoincrement=True)
    phage_name = Column(String(255), nullable=False)
    ncbi_accession = Column(String(50), nullable=False, unique=True)
    ncbi_taxid = Column(Integer)
    lifestyle = Column(Enum('LYTIC', 'TEMPERATE', 'CHRONIC', 'UNKNOWN', name='phage_lifestyle'), default='UNKNOWN')
    genome_length = Column(Integer, CheckConstraint('genome_length > 0'), nullable=False)
    gc_content = Column(Float, CheckConstraint('gc_content >= 0.0 AND gc_content <= 100.0'), nullable=False)
    isolation_host_taxid = Column(Integer, ForeignKey('hosts.host_taxid', ondelete='SET NULL'))
    valid_from = Column(DateTime, nullable=False, server_default=func.now())
    valid_to = Column(DateTime, nullable=False, default=datetime(9999, 12, 31, 23, 59, 59))
    
    host = relationship("Host", back_populates="phages")
    xrefs = relationship("PhageXRef", back_populates="phage", cascade="all, delete-orphan")
    metadata_rel = relationship("PhageMetadata", back_populates="phage", uselist=False, cascade="all, delete-orphan")


class PhageXRef(Base):
    __tablename__ = 'phage_xrefs'
    
    xref_id = Column(Integer, primary_key=True, autoincrement=True)
    upd_id = Column(Integer, ForeignKey('phages.upd_id', ondelete='CASCADE'))
    source_db_name = Column(String(100), nullable=False)
    source_internal_id = Column(String(100), nullable=False)
    
    phage = relationship("Phage", back_populates="xrefs")


class PhageMetadata(Base):
    __tablename__ = 'phage_metadata'
    
    upd_id = Column(Integer, ForeignKey('phages.upd_id', ondelete='CASCADE'), primary_key=True)
    geographic_location = Column(String(255))
    isolation_country = Column(String(100))
    publication_doi = Column(String(100))
    raw_attributes = Column(JSON)
    
    phage = relationship("Phage", back_populates="metadata_rel")
